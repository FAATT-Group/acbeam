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
%   Computes the steering vector h [M x Ngrid x Nf] for compact dipoles of
%   prescribed axis n, following the dipole transfer vector of Eq. (26) in
%   Liu, Quayle, Dowling & Sijtsma (2008).
%
%   The dipole transfer function is the convective monopole transfer
%   function g_mono = A * exp(-j*omega*(te - t0)) (acbeam.steering.monopole,
%   unnormalized) multiplied by a dimensionless directivity D:
%
%     g(m, n, f) = D(m, n) * g_mono(m, n, f)
%     D(m, n)    = j * c * [ n . nabla(Delta te)(m, n) ]
%
%   D is the dipole characteristic term of Liu et al. (2008, Eq. 18),
%   DPL = -j*omega*l.nabla(Delta te), divided by the factor omega*l/c. It
%   equals cos(theta) for Mach = 0, so |D| = 1 in the dipole direction.
%
%   The gradient of the emission time delay follows Liu et al. (2008,
%   Eqs. 13-15), with r = x_m - xi_n and the flow vector M:
%
%     r_alpha         = sqrt( (M . r)^2 + beta^2 * |r|^2 ),  beta^2 = 1 - |M|^2
%     nabla(r_alpha)  = [ (M . r) * M + beta^2 * r ] / r_alpha
%     nabla(Delta te) = [ -M + nabla(r_alpha) ] / (c * beta^2)
%
%   The flow vector follows the convention of acbeam.steering.monopole:
%   cfg.physics.Mach > 0 is a flow towards -x in the array coordinates,
%   i.e. M = [-Mach, 0, 0] (towards +x in the wind-tunnel frame after
%   the flipX of acbeam.results.map).
%
%   Normalization (normalized = true) is applied to the full dipole
%   vector g, in the form of Sijtsma (2004), so that a dipole field
%   p = s * g gives b = h^H C h = |s|^2 exactly, for any orientation:
%
%     h = g / sum_m |g_m|^2                                  (DR off)
%     h = g / sqrt( (sum_m |g_m|^2)^2 - sum_m |g_m|^4 )      (DR on)
%
%   The source level is therefore the pressure squared that the dipole
%   produces at the reference distance R_on (grid point to array origin)
%   in its direction of maximum radiation. For a dipole radiating normal
%   to the array it is close to the CBF (monopole) level.
%
%   Applying DPL to the already normalized monopole vector (versions
%   before 1.0.0) gives levels scaled by about (omega/c)^2 and dependent
%   on the dipole orientation. The monopole normalization of Amaral et
%   al. (2019), sum_m |g_m|, is also not used here: with the strongly
%   varying |D| of a dipole it biases the level by the mean of |D|.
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
%             .physics.Mach     freestream Mach number (scalar)          [-]
%             .mesh.z           array-to-scan-plane distance             [m]
%             .proc.DiagonalRemove  selects the normalization above
%             .freqVector       frequency vector (dependent property)    [Hz]
%             .compute.use_gpu  enable GPU acceleration
%
% OPTIONS (name-value)
%   normalized  logical         apply the normalization above (default = true)
%   dipole_axis double          dipole orientation [nx ny nz] or [Ngrid x 3]
%                               (default = [0; 0; 1])
%   n_vec       double          alias for dipole_axis
%   frequency   double          frequencies to evaluate [Hz] (default: cfg.freqVector)
%   verbose     logical         print GPU messages (default = true)
%
% OUTPUT
%   h   [M x Ngrid x Nf]        dipole steering vector (complex)
%
% SEE ALSO
%   acbeam.steering.monopole, acbeam.algorithms.dbf, acbeam.algorithms.cbf
%
% REFERENCES
%   Liu, Y., Quayle, A. R., Dowling, A. P., & Sijtsma, P. (2008).
%   Beamforming correction for dipole measurement using two-dimensional
%   microphone arrays. JASA, 124(1), 182-191. [Equations 13-18 and 26].
%
%   Sijtsma, P. (2004). Experimental techniques for identification and
%   characterisation of noise sources. In Advances in Aeroacoustics and
%   Applications, VKI Lecture Series 2004-05.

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
    % 1. Baseline monopole transfer function (unnormalized)
    %
    % g_mono = A * exp(-j*omega*(te - t0)), convective, on the configured
    % device. The normalization is applied to the full dipole vector below.
    % ------------------------------------------------------------------
    h = acbeam.steering.monopole(array, mesh, cfg, normalized=false, ...
        frequency=options.frequency, verbose=options.verbose);

    % ------------------------------------------------------------------
    % 2. Unpack parameters
    % ------------------------------------------------------------------
    M         = size(array, 1);    % number of microphones
    z         = cfg.mesh.z;        % array-to-scan-plane distance        [m]
    c         = cfg.physics.c;     % speed of sound                      [m/s]
    Ma        = cfg.physics.Mach;  % freestream Mach number              [—]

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
    % Following Eq. (13) of Liu, Quayle, Dowling & Sijtsma (2008), with
    % r = x_m - xi_n (microphone minus grid point):
    %
    %   beta^2  = 1 - ||M||^2
    %   r_alpha = sqrt( (M . r)^2 + beta^2 * r^2 )
    %
    % Flow convention of acbeam.steering.monopole: Mach > 0 is a flow
    % towards -x in the array coordinates, so M = [-Mach, 0, 0].
    % ------------------------------------------------------------------
    Mx = -Ma;
    My = zeros(1, 1, 'like', rx);
    Mz = zeros(1, 1, 'like', rx);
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
    % 10. Dimensionless dipole directivity and transfer function (Eq. 26)
    %
    %   D(m, n)    = j * c * [ n_unit . nabla(Delta te) ]   (= cos(theta) at Mach = 0)
    %   g(m, n, f) = D(m, n) * g_mono(m, n, f)
    %
    % D is DPL = -j*omega*l.nabla(Delta te) (Eq. 18) divided by omega*l/c,
    % so the dipole level is referred to its direction of maximum radiation.
    % ------------------------------------------------------------------
    D = 1i .* c .* reshape(proj, M, Ngrid, 1);                  % [M x Ngrid x 1]
    h = D .* h;                                                  % [M x Ngrid x Nf]

    % ------------------------------------------------------------------
    % 11. Normalization of the full dipole vector (Sijtsma form)
    %
    %   DR off: h = g / sum_m |g_m|^2
    %   DR on : h = g / sqrt( (sum_m |g_m|^2)^2 - sum_m |g_m|^4 )
    %
    % A dipole field p = s * g then gives b = h^H C h = |s|^2 exactly.
    % ------------------------------------------------------------------
    if options.normalized
        g2 = abs(h).^2;                                          % [M x Ngrid x Nf]
        if isfield(cfg.proc, 'DiagonalRemove') && cfg.proc.DiagonalRemove
            nrm = sqrt(sum(g2, 1).^2 - sum(g2.^2, 1));           % [1 x Ngrid x Nf]
        else
            nrm = sum(g2, 1);                                    % [1 x Ngrid x Nf]
        end
        h = h ./ nrm;
    end

end
