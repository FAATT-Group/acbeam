function psf = psf(array, mesh, cfg, options)
% ACBEAM.ARRAY.PSF  Computes the Point Spread Function (PSF) of a microphone array.
%
% USAGE
%   psf = acbeam.array.psf(array, mesh, cfg)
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
%           to all M microphones — shape [M x 1]
%     G_n : transfer function vector from grid point n to all M microphones
%           — shape [M x 1]
%     ||.|| denotes the L2 norm (here equal to sqrt(M) for unit-amplitude
%           plane waves)
%    ^H     denotes the Hermitian (conjugate transpose)
%
%   The transfer function used is the free-field monopole Green's function:
%
%     G(r, f) = exp(-j * 2*pi*f * r / c)
%
%   where r is the distance from the source to the microphone [m].
%
%   PSF = 1 at the reference point (mesh center) by construction.
%   PSF < 1 everywhere else, with the main lobe width determined by
%   the array aperture and frequency.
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
%   - The PSF is purely a property of the array geometry and frequency —
%     it does not depend on the measured data or the source field.
%   - GPU acceleration transfers r_mn and the frequency loop to GPU.
%     For large grids (Ny*Nx > 10^4) and many frequencies, GPU provides
%     significant speedup. Uses pagefun for batched matrix operations.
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
    end

    % ------------------------------------------------------------------
    % Unpack parameters
    % ------------------------------------------------------------------
    M           = size(array, 1);          % number of microphones
    z           = cfg.mesh.z;             % array-to-scan-plane distance  [m]
    c           = cfg.physics.c;          % speed of sound                [m/s]
    frequency   = cfg.freqVector;         % [1 x Nf]                      [Hz]
    Nf          = numel(frequency);

    % Flatten grid — shape [Ngrid x 1]
    X = mesh.X(:);
    Y = mesh.Y(:);
    Ngrid = numel(X);

    % ------------------------------------------------------------------
    % Reference point: mesh center at scan plane depth z
    % mesh_center : [1 x 3]
    % ------------------------------------------------------------------
    mesh_center = [mesh.center, z];       % [Cx, Cy, z]

    % ------------------------------------------------------------------
    % Grid points matrix — shape [Ngrid x 3]
    % Each row: [x_n, y_n, z] coordinates of one scan plane point
    % ------------------------------------------------------------------
    grid_points = [X, Y, z * ones(Ngrid, 1)];

    % ------------------------------------------------------------------
    % Distance: mesh center → each microphone
    %
    %   r_mt(m) = || mesh_center - array(m,:) ||_2
    %
    % Shape: [1 x M] (row vector for broadcasting with omega)
    % ------------------------------------------------------------------
    r_mt = vecnorm(repmat(mesh_center, M, 1) - array, 2, 2)';   % [1 x M]

    % ------------------------------------------------------------------
    % Distance: each grid point → each microphone
    %
    %   r_mn(n,m) = || grid_points(n,:) - array(m,:) ||_2
    %
    % Computed via the expanded squared Euclidean distance formula:
    %   ||a - b||^2 = ||a||^2 + ||b||^2 - 2*a·b^T
    %
    % This avoids explicit broadcasting loops and is fully vectorized.
    % Shape: [Ngrid x M]
    % ------------------------------------------------------------------
    grid_sq = sum(grid_points .^ 2, 2);          % [Ngrid x 1]
    mic_sq  = sum(array .^ 2, 2)';               % [1 x M]
    r_mn    = sqrt(grid_sq + mic_sq - 2 * (grid_points * array'));  % [Ngrid x M]

    % ------------------------------------------------------------------
    % Angular frequency vector — shape [Nf x 1]
    % ------------------------------------------------------------------
    omega = 2 * pi * frequency(:);               % [Nf x 1]

    % ------------------------------------------------------------------
    % Transfer function: mesh center → microphones
    %
    %   G_t(f,m) = exp(-j * omega(f) * r_mt(m) / c)
    %
    % Shape: [Nf x M]
    % L2 norm of G_t = sqrt(M) for unit-amplitude monopoles
    % ------------------------------------------------------------------
    Gt          = exp(-1j * omega * r_mt / c);   % [Nf x M]
    Gt_norm     = sqrt(M);                        % scalar: L2 norm of each row
    Gt_H_norm   = Gt' / Gt_norm;                 % [M x Nf] — normalized Hermitian

    % ------------------------------------------------------------------
    % GPU transfer (if enabled)
    % ------------------------------------------------------------------
    use_gpu = cfg.compute.use_gpu;
    if use_gpu
        try
            gpuDevice(cfg.compute.gpu_device);
            r_mn       = gpuArray(r_mn);
            omega      = gpuArray(omega);
            Gt_H_norm  = gpuArray(Gt_H_norm);
            fprintf('[acbeam.array.psf] Running on GPU (device %d).\n', cfg.compute.gpu_device);
        catch ME
            if cfg.compute.fallback_cpu
                warning('[acbeam.array.psf] GPU unavailable: %s. Falling back to CPU.', ME.message);
                use_gpu = false;
            else
                rethrow(ME);
            end
        end
    end

    % ------------------------------------------------------------------
    % PSF computation — frequency loop
    %
    % For each frequency k:
    %   G_n(n,m) = exp(-j * omega_k * r_mn(n,m) / c)   [Ngrid x M]
    %   Gn_norm  = sqrt(M)                               scalar
    %
    %   PSF(n,k) = | (G_n / Gn_norm) * (G_t_k / ||G_t_k||)^H |^2
    %            = | (G_n / sqrt(M)) * Gt_H_norm_k^T |^2
    %
    % The matrix product (Ngrid x M) * (M x 1) → (Ngrid x 1)
    % gives the PSF at all grid points simultaneously.
    % ------------------------------------------------------------------
    psf_flat = zeros(Ngrid, Nf);

    if use_gpu
        psf_flat = gpuArray(psf_flat);
    end

    for k = 1:Nf
        omega_k      = omega(k);
        Gt_H_norm_k  = Gt_H_norm(:, k);        % [M x 1]

        % transfer function: grid points → microphones
        Gn      = exp(-1j * omega_k * r_mn / c); % [Ngrid x M]
        Gn_norm = sqrt(M);                         % L2 norm (same for all rows)

        % PSF at all grid points for frequency k
        psf_flat(:, k) = abs((Gn / Gn_norm) * Gt_H_norm_k) .^ 2;
    end

    % ------------------------------------------------------------------
    % Gather from GPU and reshape to [Ny x Nx x Nf]
    % ------------------------------------------------------------------
    psf_flat = gather(psf_flat);
    psf      = reshape(psf_flat, [mesh.gridSize, Nf]);

    % ------------------------------------------------------------------
    % Save (optional)
    % ------------------------------------------------------------------
    if options.saveFile
        if isempty(options.pathSave)
            error('[acbeam.array.psf] options.pathSave must be specified when saveFile=true.');
        end
        namePSF   = sprintf('PSF_%.1f-%.1fHz_array_%s.mat', ...
                            frequency(1), frequency(end), options.arrayName);
        save_path = fullfile(options.pathSave, namePSF);
        save(save_path, 'psf', '-v7.3');
        fprintf('[acbeam.array.psf] PSF saved to: %s\n', save_path);
    end

end