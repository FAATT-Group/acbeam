function h = dipole(array, mesh, cfg, options)
% ACBEAM.STEERING.DIPOLE  Computes the steering vector for compact dipole sources.
%
% USAGE
%   h = acbeam.steering.dipole(array, mesh, cfg)
%   h = acbeam.steering.dipole(array, mesh, cfg, dipole_axis=[0; 0; 1])
%   h = acbeam.steering.dipole(array, mesh, cfg, normalized=false)
%   h = acbeam.steering.dipole(array, mesh, cfg, frequency=fvec(kb:k_end))
%
% DESCRIPTION
%   Computes the steering vector h [M x Ngrid x Nf] for compact dipole
%   acoustic sources according to the rigorous convective formulation of
%   Eq. (26) in Liu, Quayle, Dowling & Sijtsma (2008).
%
%   The dipole steering vector is obtained by multiplying the baseline
%   convective monopole steering vector by the dipole characteristic term DPL:
%
%     h_dipole(m, n, f) = DPL(m, n, f) .* h_monopole(m, n, f)
%
%   where:
%     DPL(m, n, f) = -1i * omega(f) * [ (l / l) . nabla(Delta te) ]
%                  = -1i * 2*pi*f * [ n_unit . nabla(Delta te) ]
%
%   The spatial gradient of the emission time delay nabla(Delta te) accounts
%   for uniform convective flow (Mach number vector M = [Mx, My, Mz]):
%
%     1. Convective distance:
%          r_alpha = sqrt( (M . r)^2 + beta^2 * r^2 )
%        where beta^2 = 1 - ||M||^2, r = ||x_m - xi_n||_2.
%
%     2. Spatial gradient of convective distance:
%          nabla(r_alpha) = [ (M . r) * M + beta^2 * r ] / r_alpha
%
%     3. Spatial gradient of emission time delay:
%          nabla(Delta te) = [ -M + nabla(r_alpha) ] / (c * beta^2)
%
%   In the limit of zero flow (Mach = 0), this simplifies analytically to:
%     nabla(Delta te) = (r / r) / c = e_r / c
%     DPL             = -1i * (omega / c) * (n_unit . e_r) = -1i * k * cos(theta)
%
%   This formulation accurately preserves:
%     - The exact "figure-of-8" dipole directivity in arbitrary convective flow.
%     - The 180-degree phase inversion across the dipole nodal plane.
%     - The exact physical scaling with acoustic wavenumber k = omega / c.
%     - Perfect phase alignment and focal source reconstruction in DBF.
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
%             .physics.Mach     freestream Mach number (scalar or 1x3)   [—]
%             .mesh.z           array-to-scan-plane distance             [m]
%             .freqVector       frequency vector (dependent property)    [Hz]
%             .compute.use_gpu  enable GPU acceleration
%
% OPTIONS (name-value)
%   normalized  logical         apply monopole normalization (default = true)
%   dipole_axis double          unit dipole orientation vector [nx; ny; nz]
%                               or [1 x 3] or [Ngrid x 3] (default = [0; 0; 1])
%   n_vec       double          alias for dipole_axis
%   frequency   double          frequencies to evaluate [Hz] (default: cfg.freqVector)
%   verbose     logical         print GPU messages (default = true)
%
% OUTPUT
%   h   [M x Ngrid x Nf]        rigorous dipole steering vector (complex)
%
% NOTES
%   - Leverages acbeam.steering.monopole for baseline wave propagation,
%     convective delay, and array aperture normalization.
%   - Vectorized across all microphones, grid points, and frequencies.
%   - GPU acceleration executes natively without host-device transfer overhead
%     when cfg.compute.use_gpu is enabled.
%
% SEE ALSO
%   acbeam.steering.monopole, acbeam.algorithms.dbf, acbeam.algorithms.cbf
%
% REFERENCES
%   Liu, Y., Quayle, A. R., Dowling, A. P., & Sijtsma, P. (2008).
%   Beamforming correction for dipole measurement using two-dimensional
%   microphone arrays. JASA, 124(1), 182-191. [Equations 13-18 and 26].
%
%   Sarradj, E. (2012). Three-Dimensional Acoustic Source Mapping with
%   Different Beamforming Steering Vector Formulations. Advances in
%   Acoustics and Vibration, 2012, 12.

    arguments (Input)
        array (:,3) double
        mesh  struct
        cfg   (1,1) acbeam.config
        options.normalized  logical = true
        options.dipole_axis double  = [0; 0; 1]
        options.n_vec       double  = []
        options.frequency   double  = []
        options.verbose     logical = true
    end

    arguments (Output)
        h (:,:,:) {mustBeNumeric}
    end

    % ------------------------------------------------------------------
    % 1. Baseline monopole steering vector
    %
    % Computes the convectively corrected monopole steering vector h_mono
    % with aperture normalization and GPU acceleration as configured.
    % ------------------------------------------------------------------
    h = acbeam.steering.monopole(array, mesh, cfg, normalized=options.normalized, ...
        frequency=options.frequency, verbose=options.verbose);

    % ------------------------------------------------------------------
    % 2. Unpack parameters
    % ------------------------------------------------------------------
    M         = size(array, 1);    % number of microphones
    z         = cfg.mesh.z;        % array-to-scan-plane distance        [m]
    c         = cfg.physics.c;     % speed of sound                      [m/s]
    Ma        = cfg.physics.Mach;  % freestream Mach number              [—]
    if isempty(options.frequency)
        frequency = cfg.freqVector;    % [1 x Nf]                        [Hz]
    else
        frequency = options.frequency;
    end

    % Flatten grid — [Ngrid x 3]
    X     = mesh.X(:);
    Y     = mesh.Y(:);
    Ngrid = numel(X);
    Z     = z * ones(Ngrid, 1);

    grid_points = [X, Y, Z];       % [Ngrid x 3]

    % ------------------------------------------------------------------
    % 3. GPU device matching
    %
    % If h is already on the GPU, keep all intermediate coordinate and
    % vector operations on the device to avoid costly host-device transfers.
    % ------------------------------------------------------------------
    is_gpu = isa(h, 'gpuArray');
    if is_gpu
        grid_points = gpuArray(grid_points);
        array       = gpuArray(array);
        frequency   = gpuArray(frequency);
    end

    % ------------------------------------------------------------------
    % 4. Resolve dipole orientation unit vector (n_unit)
    %
    % Represents the unit orientation vector l / l of the dipole axis.
    % Supports both a single global direction [1 x 3] or spatially
    % varying surface normals [Ngrid x 3].
    % ------------------------------------------------------------------
    if ~isempty(options.n_vec)
        n = options.n_vec;
    else
        n = options.dipole_axis;
    end

    if isvector(n) && numel(n) == 3
        norm_n = norm(n);
        if norm_n == 0
            error('acbeam:steering:dipole:zeroNorm', 'dipole_axis must not be a zero vector.');
        end
        n_unit = reshape(n, 1, 3) / norm_n; % [1 x 3]
        if is_gpu
            n_unit = gpuArray(n_unit);
        end
        is_spatially_varying = false;
    elseif size(n, 2) == 3 && size(n, 1) == Ngrid
        norm_n = vecnorm(n, 2, 2);
        if any(norm_n == 0)
            error('acbeam:steering:dipole:zeroNorm', 'dipole_axis has rows with zero norm.');
        end
        n_unit = n ./ norm_n;               % [Ngrid x 3]
        if is_gpu
            n_unit = gpuArray(n_unit);
        end
        is_spatially_varying = true;
    else
        error('acbeam:steering:dipole:invalidDim', ...
            'dipole_axis must be a 3-element vector [nx, ny, nz] or an [Ngrid x 3] matrix.');
    end

    % ------------------------------------------------------------------
    % 5. Relative position vector: source grid point n -> microphone m
    %
    %   r_vec(m, n) = array(m, :) - grid_points(n, :)
    %   r(m, n)     = || r_vec(m, n) ||_2
    %
    % Shape: [M x Ngrid]
    % ------------------------------------------------------------------
    rx = array(:, 1) - transpose(grid_points(:, 1));  % [M x Ngrid]
    ry = array(:, 2) - transpose(grid_points(:, 2));  % [M x Ngrid]
    rz = array(:, 3) - transpose(grid_points(:, 3));  % [M x Ngrid]

    r = sqrt(rx.^2 + ry.^2 + rz.^2);                 % [M x Ngrid]

    % ------------------------------------------------------------------
    % 6. Convective parameters and convective distance (r * alpha)
    %
    % Following Eq. (13) of Liu, Quayle, Dowling & Sijtsma (2008):
    %
    %   beta^2  = 1 - ||M||^2
    %   r_alpha = sqrt( (M . r)^2 + beta^2 * r^2 )
    %
    % For mean flow along the x-axis (M = [Ma, 0, 0]):
    %   M . r   = Ma * rx
    %   r_alpha = sqrt( rx^2 + beta^2 * (ry^2 + rz^2) )
    % ------------------------------------------------------------------
    M_vec = reshape(Ma, 1, []);
    if isscalar(M_vec)
        Mx = M_vec(1);
        My = zeros(1, 1, 'like', rx);
        Mz = zeros(1, 1, 'like', rx);
    else
        Mx = M_vec(1);
        My = M_vec(2);
        Mz = M_vec(3);
    end
    M_sq  = Mx.^2 + My.^2 + Mz.^2;
    beta2 = 1 - M_sq;

    M_dot_r = Mx .* rx + My .* ry + Mz .* rz;         % [M x Ngrid]
    r_alpha = sqrt(M_dot_r.^2 + beta2 .* r.^2);        % [M x Ngrid]
    r_alpha = max(r_alpha, eps);                       % Guard against division by zero

    % ------------------------------------------------------------------
    % 7. Spatial gradient of convective distance: grad(r * alpha)
    %
    % Following Eq. (14) of Liu, Quayle, Dowling & Sijtsma (2008):
    %
    %   nabla(r * alpha) = [ (M . r) * M + beta^2 * r ] / (r * alpha)
    %
    % Components:
    %   grad_r_alpha_x = [ (M . r) * Mx + beta^2 * rx ] / r_alpha
    %   grad_r_alpha_y = [ (M . r) * My + beta^2 * ry ] / r_alpha
    %   grad_r_alpha_z = [ (M . r) * Mz + beta^2 * rz ] / r_alpha
    % ------------------------------------------------------------------
    grad_r_alpha_x = (M_dot_r .* Mx + beta2 .* rx) ./ r_alpha;  % [M x Ngrid]
    grad_r_alpha_y = (M_dot_r .* My + beta2 .* ry) ./ r_alpha;  % [M x Ngrid]
    grad_r_alpha_z = (M_dot_r .* Mz + beta2 .* rz) ./ r_alpha;  % [M x Ngrid]

    % ------------------------------------------------------------------
    % 8. Spatial gradient of emission time delay: grad(Delta te)
    %
    % Following Eq. (15) of Liu, Quayle, Dowling & Sijtsma (2008):
    %
    %   nabla(Delta te) = [ -M + nabla(r * alpha) ] / (c * beta^2)
    %
    % Components:
    %   grad_te_x = ( -Mx + grad_r_alpha_x ) / (c * beta^2)
    %   grad_te_y = ( -My + grad_r_alpha_y ) / (c * beta^2)
    %   grad_te_z = ( -Mz + grad_r_alpha_z ) / (c * beta^2)
    % ------------------------------------------------------------------
    den_grad  = c * beta2;                                      % scalar
    grad_te_x = (-Mx + grad_r_alpha_x) ./ den_grad;             % [M x Ngrid]
    grad_te_y = (-My + grad_r_alpha_y) ./ den_grad;             % [M x Ngrid]
    grad_te_z = (-Mz + grad_r_alpha_z) ./ den_grad;             % [M x Ngrid]

    % ------------------------------------------------------------------
    % 9. Directional projection along dipole axis: n_unit . grad(Delta te)
    %
    % Projects the spatial gradient of arrival time onto the unit dipole axis:
    %   proj(m, n) = n_unit . nabla(Delta te)
    %
    % Shape: [M x Ngrid]
    % ------------------------------------------------------------------
    if ~is_spatially_varying
        proj = n_unit(1) .* grad_te_x + ...
               n_unit(2) .* grad_te_y + ...
               n_unit(3) .* grad_te_z;                         % [M x Ngrid]
    else
        nx = reshape(n_unit(:, 1), 1, Ngrid);                   % [1 x Ngrid]
        ny = reshape(n_unit(:, 2), 1, Ngrid);                   % [1 x Ngrid]
        nz = reshape(n_unit(:, 3), 1, Ngrid);                   % [1 x Ngrid]
        proj = nx .* grad_te_x + ny .* grad_te_y + nz .* grad_te_z; % [M x Ngrid]
    end

    % ------------------------------------------------------------------
    % 10. Dipole characteristic term (DPL) — broadcasting over frequency
    %
    % Following Eq. (18) and Eq. (26) of Liu, Quayle, Dowling & Sijtsma (2008):
    %
    %   DPL(m, n, f) = -1i * omega(f) * [ n_unit . nabla(Delta te) ]
    %
    % where:
    %   omega(f) = 2 * pi * f
    %
    % Shapes:
    %   proj_3d  : [M x Ngrid x 1]
    %   omega_3d : [1 x 1 x Nf]
    %   DPL      : [M x Ngrid x Nf]
    % ------------------------------------------------------------------
    omega_3d = reshape(2 * pi * frequency, 1, 1, []);           % [1 x 1 x Nf]
    proj_3d  = reshape(proj, M, Ngrid, 1);                      % [M x Ngrid x 1]

    DPL = -1i .* omega_3d .* proj_3d;                           % [M x Ngrid x Nf]

    % ------------------------------------------------------------------
    % 11. Apply dipole correction to monopole steering vector (Eq. 26)
    %
    %   h_dipole(m, n, f) = DPL(m, n, f) .* h_monopole(m, n, f)
    %
    % Shape: [M x Ngrid x Nf]
    % ------------------------------------------------------------------
    h = DPL .* h;

end
