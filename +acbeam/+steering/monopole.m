function h = monopole(array, mesh, cfg, options)
% ACBEAM.STEERING.MONOPOLE  Computes the steering vector for monopole sources.
%
% USAGE
%   h = acbeam.steering.monopole(array, mesh, cfg)
%   h = acbeam.steering.monopole(array, mesh, cfg, normalized=false)
%   h = acbeam.steering.monopole(array, mesh, cfg, frequency=fvec)
%   h = acbeam.steering.monopole(array, mesh, cfg, frequency=fvec, normalized=true)
%
% DESCRIPTION
%   Computes the normalized steering vector h [M x Ngrid x Nf] for each
%   combination of microphone, scan plane grid point and frequency.
%   The steering vector models spherical wave propagation from a monopole
%   source at each grid point to each microphone, including convective
%   correction for flow (Mach number).
%
%   The transfer function from grid point n to microphone m is:
%
%     g(r_mn, f) = (R_on / R_mn) * exp(-j * 2*pi*f * (te - t0))
%
%   where R_on and R_mn are the convectively corrected distances from the
%   reference point (array origin) to the grid point and microphone
%   respectively, and te, t0 are the corresponding wave propagation times
%   accounting for the Mach correction.
%
%   For Mach = 0 this reduces to the standard free-field monopole:
%
%     g(r_mn, f) = exp(-j * 2*pi*f * r_mn / c)
%
%   The steering vector is normalized following Eq. (2) in Amaral et al.
%   (2019), which ensures the output of the CBF is independent of the
%   array size:
%
%     h(n,f) = g(n,f) / sqrt( sum_m sum_m' |g_m| |g_m'| )
%
%   If options.frequency is provided, h is evaluated only for that subset
%   of frequencies, drastically reducing memory usage when batching.
%
% INPUT
%   array   (:,3) double        microphone positions [x y z]             [m]
%                               shape: [M x 3]
%   mesh    struct              scan plane grid (from acbeam.mesh.build)
%             .X      [Ny x Nx] x-coordinates of grid points             [m]
%             .Y      [Ny x Nx] y-coordinates of grid points             [m]
%             .gridSize [1x2]   [Ny Nx]
%   cfg     (1,1) acbeam.config configuration object
%             .physics.c        speed of sound                           [m/s]
%             .physics.Mach     freestream Mach number                   [—]
%             .mesh.z           array-to-scan-plane distance             [m]
%             .freqVector       frequency vector (dependent property)    [Hz]
%             .compute.use_gpu  enable GPU acceleration
%
% OPTIONS (name-value)
%   normalized logical          apply normalization (default = true)
%   frequency  double           frequency vector [Hz] (default = cfg.freqVector)
%   verbose    logical          display info messages (default = true)
%
% OUTPUT
%   h   [M x Ngrid x Nf]   normalized steering vector (complex)
%
% NOTES
%   - GPU transfer happens before any computation so all heavy operations
%     run on device. Use cfg.compute.use_gpu = true to enable.
%   - Broadcasting over frequency is used to compute h for all Nf
%     frequencies simultaneously. For large Nf or Ngrid this may exceed
%     GPU VRAM — in that case consider splitting into frequency blocks.
%   - 'like' idiom is used for zero allocation to stay on the same device.
%   - For Mach = 0, the convective correction terms simplify to standard
%     free-field distances and the formula reduces to a pure phase delay.
%
% EXAMPLE
%   array = load('array_24mics.txt');
%   mesh  = acbeam.mesh.build(cfg);
%   h     = acbeam.steering.monopole(array, mesh, cfg);
%   % h: [M x Ngrid x Nf] — use slice h(:,:,k) in beamforming loop
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.array.psf, acbeam.mesh.build
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.
%
%   Sarradj, E. (2012). Three-Dimensional Acoustic Source Mapping with
%   Different Beamforming Steering Vector Formulations. Advances in
%   Acoustics and Vibration, 2012, 12.

    arguments (Input)
        array (:,3) double
        mesh  struct
        cfg   (1,1) acbeam.config
        options.normalized logical = true
        options.frequency double = []
        options.verbose logical = true
    end

    arguments (Output)
        h (:,:,:) {mustBeNumeric}
    end

    % ------------------------------------------------------------------
    % Unpack parameters
    % ------------------------------------------------------------------
    M         = size(array, 1);    % number of microphones
    z         = cfg.mesh.z;        % array-to-scan-plane distance        [m]
    c         = cfg.physics.c;     % speed of sound                      [m/s]
    Ma        = cfg.physics.Mach;  % freestream Mach number              [—]
    if isempty(options.frequency)
        frequency = cfg.freqVector;    % [1 x Nf]                            [Hz]
    else
        frequency = options.frequency;
    end
    Nf        = numel(frequency);

    % Flatten grid — [Ngrid x 3]
    X     = mesh.X(:);
    Y     = mesh.Y(:);
    Ngrid = numel(X);
    Z     = z * ones(Ngrid, 1);

    grid_points = [X, Y, Z];       % [Ngrid x 3]

    % ------------------------------------------------------------------
    % GPU transfer — before any computation so all heavy ops run on device
    % ------------------------------------------------------------------
    if cfg.compute.use_gpu
        try
            grid_points = gpuArray(grid_points);
            array       = gpuArray(array);
            frequency   = gpuArray(frequency);
            if options.verbose
                fprintf('[acbeam.steering.monopole] Running on GPU (device %d).\n', cfg.compute.gpu_device);
            end
        catch ME
            if cfg.compute.fallback_cpu
                if options.verbose
                    warning('[acbeam.steering.monopole] GPU unavailable: %s. Falling back to CPU.', ME.message);
                end
                cfg.compute.use_gpu = false;
            else
                rethrow(ME);
            end
        end
    end

    % ------------------------------------------------------------------
    % Distance: origin -> each grid point (reference distances)
    %
    %   r_on(n) = || grid_points(n,:) ||_2   [Ngrid x 1]
    % ------------------------------------------------------------------
    r_on = vecnorm(grid_points, 2, 2);                               % [Ngrid x 1]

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
    mic_sq  = transpose(sum(array .^ 2, 2));                                   % [1 x M]
    r_mn    = sqrt(grid_sq + mic_sq - 2 * (grid_points * transpose(array)));   % [Ngrid x M]

    % ------------------------------------------------------------------
    % Convective correction (Mach number)
    %
    % For a source at grid point n and microphone at m, the convectively
    % corrected distance R and propagation time t account for the effect
    % of mean flow at Mach number Ma in the x-direction.
    %
    % Reference point (origin -> grid point n):
    %   sinTheta_on = sqrt(r_on^2 - x_n^2) / r_on
    %   R_on        = r_on * sqrt(1 - Ma^2 * sinTheta_on^2)
    %   t0          = (-Ma * x_n + R_on) / ((1 - Ma^2) / c)
    %
    % Source to microphone (grid point n -> mic m):
    %   x_mn        = x_n - x_m
    %   sinTheta_mn = sqrt(r_mn^2 - x_mn^2) / r_mn
    %   R_mn        = r_mn * sqrt(1 - Ma^2 * sinTheta_mn^2)
    %   te          = (-Ma * x_mn + R_mn) / ((1 - Ma^2) / c)
    % ------------------------------------------------------------------
    den = (1 - Ma^2) * c;                                            % scalar

    sinTheta_on = sqrt(r_on .^ 2 - grid_points(:,1) .^ 2) ./ r_on; % [Ngrid x 1]
    R_on        = r_on .* sqrt(1 - Ma^2 .* sinTheta_on .^ 2);       % [Ngrid x 1]
    t0          = (-Ma .* grid_points(:,1) + R_on) / den;            % [Ngrid x 1]

    x_mn        = grid_points(:,1) - transpose(array(:,1));                    % [Ngrid x M]
    sinTheta_mn = sqrt(r_mn .^ 2 - x_mn .^ 2) ./ r_mn;              % [Ngrid x M]
    R_mn        = r_mn .* sqrt(1 - Ma^2 .* sinTheta_mn .^ 2);        % [Ngrid x M]
    te          = (-Ma .* x_mn + R_mn) / den;                         % [Ngrid x M]

    % ------------------------------------------------------------------
    % Amplitude and phase — transposed to [M x Ngrid]
    %
    %   A(m,n)     = R_on(n) / R_mn(n,m)   (amplitude ratio)
    %   phase(m,n) = te(n,m) - t0(n)       (relative propagation time [s])
    % ------------------------------------------------------------------
    A     = transpose((R_on ./ R_mn));    % [M x Ngrid]
    phase = transpose((te - t0));         % [M x Ngrid]

    % ------------------------------------------------------------------
    % Normalization factor (per grid point)
    %
    %   norm(n) = sqrt( sum_m A(m,n) * sum_m' A(m',n) )    [1 x Ngrid]
    %
    % For Diagonal Removal (DR), the diagonal self-products are excluded:
    %   norm(n) = sqrt( (sum_m A(m,n))^2 - sum_m A(m,n)^2 )
    %
    % This normalization follows Eq. (2) in Amaral et al. (2019) and
    % ensures the CBF output is independent of the array aperture.
    % ------------------------------------------------------------------
             
    norm = acbeam.utils.to_device(ones(1,Ngrid),cfg);  % [1 x Ngrid]
    if options.normalized
        if isfield(cfg.proc, 'DiagonalRemove') && cfg.proc.DiagonalRemove
            norm = sqrt(sum(A, 1).^2 - sum(A.^2, 1));
        else
            norm = sqrt(sum(A.^2, 1));
        end
    end
    % ------------------------------------------------------------------
    % Steering vector — broadcasting over frequency
    %
    %   h(m,n,f) = A(m,n) * exp(-j * omega(f) * phase(m,n)) / norm(n)
    %
    % Shapes: A [M x Ngrid x 1], phase [M x Ngrid x 1], omega [1 x 1 x Nf]
    % Result: h [M x Ngrid x Nf]
    %
    % NOTE: for very large Nf or Ngrid this may exceed VRAM.
    % Consider splitting into frequency blocks in that case.
    % ------------------------------------------------------------------
    omega  = reshape(2 * pi * frequency, 1, 1, []);                  % [1 x 1 x Nf]
    A_3d   = reshape(A,     M, Ngrid, 1);                            % [M x Ngrid x 1]
    ph_3d  = reshape(phase, M, Ngrid, 1);                            % [M x Ngrid x 1]
    norm3d = reshape(norm,  1, Ngrid, 1);                            % [1 x Ngrid x 1]

    h = A_3d .* exp(-1i * ph_3d .* omega) ./ norm3d;                 % [M x Ngrid x Nf]

    % h = gather(h);  % no-op on CPU

end