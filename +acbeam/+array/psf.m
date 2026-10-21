function [psf, fvec] = psf(array, mesh, cfg, options)
% ACBEAM.ARRAY.PSF  Computes the Point Spread Function (PSF) of a microphone array.
%
% USAGE
%   psf = acbeam.array.psf(array, mesh, cfg)
%   [psf, fvec] = acbeam.array.psf(array, mesh, cfg)
%   psf = acbeam.array.psf(array, mesh, cfg, saveFile=true, pathSave="...", arrayName="...")
%
% DESCRIPTION
%   The PSF describes the spatial response of the microphone array to a
%   unit point source located at the scan plane center (mesh.center).
%   It quantifies the array's ability to resolve acoustic sources and
%   is used to normalize the beamforming output map.
%
%   The PSF at grid point n for frequency f is defined as:
%
%     PSF(n,f) = | (G_n / ||G_n||) * (G_t / ||G_t||)^H |^2
%
%   where:
%     G_t : transfer function vector from the reference point (mesh center)
%           to all M microphones — shape [1 x M]
%     G_n : transfer function vector from grid point n to all M microphones
%           — shape [Ngrid x M]
%     ||.|| denotes the L2 norm equal to sqrt(M) for unit-amplitude monopoles
%     ^H    denotes the Hermitian (conjugate transpose)
%
%   The transfer function is the free-field monopole Green's function:
%
%     G(r, f) = exp(-j * 2*pi*f * r / c)
%
%   where r is the distance from the source to the microphone [m].
%   PSF = 1 at the reference point by construction, PSF < 1 elsewhere.
%
% INPUT
%   array   (:,3) double        microphone positions [x y z]             [m]
%                               shape: [M x 3]
%   mesh    struct              scan plane grid (from acbeam.mesh.build)
%             .X      [Ny x Nx] x-coordinates of grid points             [m]
%             .Y      [Ny x Nx] y-coordinates of grid points             [m]
%             .center [1x2]     scan plane center [Cx Cy]                [m]
%             .gridSize [1x2]   [Ny Nx]
%   cfg     (1,1) acbeam.config configuration object
%             .physics.c        speed of sound                           [m/s]
%             .mesh.z           array-to-scan-plane distance             [m]
%             .freqVector       frequency vector (dependent property)    [Hz]
%             .compute.use_gpu  enable GPU acceleration
%
% OPTIONS (name-value)
%   saveFile   logical   save PSF to .mat file (default: false)
%   pathSave   string    directory for saving (required if saveFile=true)
%   arrayName  string    label used in the file name (default: '')
%
% OUTPUT
%   psf   [Ny x Nx x Nf] double   PSF values in [0,1] for each grid point
%                                  and frequency. Normalized so PSF=1 at
%                                  mesh center.
%
% NOTES
%   - GPU transfer happens before any computation — all heavy operations
%     (distance matrices, exp) run on GPU when use_gpu=true.
%   - Gn is computed inside the frequency loop (not pre-allocated as
%     [Ngrid x M x Nf]) to avoid memory saturation. For Ngrid=729,
%     M=35, Nf=8193 a full 3D Gn would require ~3.4 GB — impractical on GPU.
%   - zeros(...,'like',r_mn) keeps psf_flat on the same device as r_mn
%     (GPU or CPU) without an explicit gpuArray call.
%   - The file is saved in v7.3 format (HDF5) to enable partial loading
%     by frequency slice via matfile().
%
% EXAMPLE
%   array = load('array_24mics.txt');
%   mesh  = acbeam.mesh.build(cfg);
%   psf   = acbeam.array.psf(array, mesh, cfg);
%   psf   = acbeam.array.psf(array, mesh, cfg, saveFile=true, ...
%               pathSave="results/", arrayName="array24");
%
% SEE ALSO
%   acbeam.array.beamwidth, acbeam.mesh.build, acbeam.algorithms.cbf
%
% REFERENCES
%   Sijtsma, P. (2010). Experimental techniques for identification and
%   characterisation of noise sources. NLR Technical Report NLR-TP-2010-549.
%
%   Brooks, T.F. and Humphreys, W.M. (2006). A Deconvolution Approach for
%   the Mapping of Acoustic Sources (DAMAS). Journal of Sound and Vibration,
%   294, 856-879.

    arguments (Input)
        array   (:,3) double
        mesh    struct
        cfg     (1,1) acbeam.config
        options.saveFile  logical = false
        options.pathSave  string  = ''
        options.arrayName string  = ''
    end

    arguments (Output)
        psf
        fvec
    end

    % ------------------------------------------------------------------
    % Unpack parameters
    % ------------------------------------------------------------------
    M         = size(array, 1);    % number of microphones
    z         = cfg.mesh.z;        % array-to-scan-plane distance        [m]
    c         = cfg.physics.c;     % speed of sound                      [m/s]
    frequency = cfg.freqVector;    % [1 x Nf]                            [Hz]
    Nf        = numel(frequency);

    % Flatten grid — [Ngrid x 3]
    X     = mesh.X(:);
    Y     = mesh.Y(:);
    Ngrid = numel(X);
    Z     = z * ones(Ngrid, 1);

    grid_points = [X, Y, Z];       % [Ngrid x 3]
    mesh_center = [mesh.center, z]; % [1 x 3]

    % ------------------------------------------------------------------
    % GPU transfer — happens before any computation so ALL heavy
    % operations (distance matrices, exp) run on device.
    % Uses 'like' idiom downstream to avoid extra gpuArray calls.
    % ------------------------------------------------------------------
    use_gpu = cfg.compute.use_gpu;
    if use_gpu
        try
            grid_points = gpuArray(grid_points);
            array       = gpuArray(array);
            mesh_center = gpuArray(mesh_center);
            frequency   = gpuArray(frequency);
            fprintf('[acbeam.array.psf] Running on GPU (device %d).\n', cfg.compute.gpu_device);
        catch ME
            if cfg.compute.fallback_cpu
                warning('[acbeam.array.psf] GPU unavailable: %s. Falling back to CPU.', ME.message);
                cfg.compute.use_gpu = false;
            else
                rethrow(ME);
            end
        end
    end

    % ------------------------------------------------------------------
    % Distance: mesh center -> each microphone
    %
    %   r_mt(m) = || mesh_center - array(m,:) ||_2
    %
    % Shape: [1 x M]
    % ------------------------------------------------------------------
    r_mt = vecnorm(repmat(mesh_center, M, 1) - array, 2, 2)';   % [1 x M]

    % ------------------------------------------------------------------
    % Distance: each grid point -> each microphone
    %
    %   r_mn(n,m) = || grid_points(n,:) - array(m,:) ||_2
    %
    % Computed via expanded squared Euclidean distance:
    %   ||a - b||^2 = ||a||^2 + ||b||^2 - 2*a*b^T
    %
    % Shape: [Ngrid x M]
    % ------------------------------------------------------------------
    grid_sq = sum(grid_points .^ 2, 2);                              % [Ngrid x 1]
    mic_sq  = sum(array .^ 2, 2)';                                   % [1 x M]
    r_mn    = sqrt(grid_sq + mic_sq - 2 * (grid_points * array'));   % [Ngrid x M]

    % ------------------------------------------------------------------
    % Angular frequency — [Nf x 1]
    % ------------------------------------------------------------------
    omega = 2 * pi * frequency(:);                                   % [Nf x 1]

    % ------------------------------------------------------------------
    % Transfer function: mesh center -> microphones
    %
    %   G_t(f,m) = exp(-j * omega(f) * r_mt(m) / c)   [Nf x M]
    %
    % Normalized Hermitian: Gt_H_norm = conj(G_t)^T / sqrt(M)  [M x Nf]
    % ------------------------------------------------------------------
    Gt        = exp(-1j * omega * r_mt / c);   % [Nf x M]
    Gt_H_norm = Gt' / sqrt(M);           % [M x Nf]

    % ------------------------------------------------------------------
    % PSF computation — frequency loop
    %
    % Gn is computed per-frequency to avoid allocating [Ngrid x M x Nf]
    % which can exceed GPU VRAM for large grids and many frequencies.
    % zeros(...,'like',r_mn) allocates on the same device as r_mn.
    %
    % For each k:
    %   Gn_k = exp(-j * omega_k * r_mn / c)   [Ngrid x M]
    %   PSF(:,k) = | (Gn_k / sqrt(M)) * Gt_H_norm_k |^2
    % ------------------------------------------------------------------
    psf_flat = zeros(Ngrid, Nf, 'like', r_mn);

    for k = 1:Nf
        Gn_k          = exp(-1j * omega(k) * r_mn / c);  % [Ngrid x M]
        psf_flat(:,k) = abs((Gn_k / sqrt(M)) * Gt_H_norm(:,k)) .^ 2;
    end

    % ------------------------------------------------------------------
    % Gather from GPU and reshape to [Ny x Nx x Nf]
    % ------------------------------------------------------------------
    psf      = reshape(psf_flat, [mesh.gridSize, Nf]);
    fvec     = gather(cfg.freqVector);

    % ------------------------------------------------------------------
    % Save (optional) — v7.3 (HDF5) enables partial loading by slice
    % ------------------------------------------------------------------
    if options.saveFile
        if isempty(options.pathSave)
            error('[acbeam.array.psf] options.pathSave must be specified when saveFile=true.');
        end
        psf = gather(psf);
        namePSF   = sprintf('PSF_%.1f-%.1fHz_array_%s.mat', ...
                            frequency(1), frequency(end), options.arrayName);
        save_path = fullfile(options.pathSave, namePSF);
        save(save_path, 'psf', '-v7.3');
        fprintf('[acbeam.array.psf] PSF saved to: %s\n', save_path);
    end

end