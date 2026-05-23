function BW = beamwidth(psf, mesh, cfg, options)
% ACBEAM.ARRAY.BEAMWIDTH  Computes the -3dB beamwidth from a precomputed PSF.
%
% USAGE
%   BW = acbeam.array.beamwidth(psf, mesh, cfg)
%   BW = acbeam.array.beamwidth(psf, mesh, cfg, factor=200)
%
% DESCRIPTION
%   Estimates the array -3dB beamwidth for each frequency by interpolating
%   the central cross-sections of the PSF and finding the half-power
%   (-3dB) points along both x and y directions.
%
%   Algorithm (per frequency):
%     1. Extract the horizontal (x) and vertical (y) centre lines of
%        the PSF — passing through the mesh centre point.
%     2. Interpolate each line by `factor` to increase resolution of
%        the -3dB crossing estimate.
%     3. Split each interpolated line at the centre index into left and
%        right halves.
%     4. Find the bracketing points around the 0.5 threshold (half power)
%        on each half.
%     5. Average the bracketing pair to estimate the -3dB position.
%     6. BW(f) = mean( |BW_x2 - BW_x1|, |BW_y2 - BW_y1| )
%
%   If no valid -3dB crossing is found in any direction, BW(f) = NaN.
%
% INPUT
%   psf    (:,:,:) double       PSF array [Ny x Nx x Nf], output of
%                               acbeam.array.psf. Values in [0,1].
%   mesh   struct               scan plane grid (from acbeam.mesh.build)
%            .X      [Ny x Nx]  x-coordinates                           [m]
%            .Y      [Ny x Nx]  y-coordinates                           [m]
%            .gridSize [1x2]    [Ny Nx]
%   cfg    (1,1) acbeam.config  configuration object
%            .freqVector        frequency vector                         [Hz]
%
% OPTIONS (name-value)
%   factor   double   interpolation factor for -3dB crossing resolution
%                     (default: 100). Higher values increase accuracy but
%                     also computation time.
%
% OUTPUT
%   BW   (1,:) double   -3dB beamwidth for each frequency               [m]
%                       BW(k) = NaN if -3dB point not found at freq k
%
% NOTES
%   - The PSF must be normalized so that PSF = 1 at the mesh centre.
%     acbeam.array.psf guarantees this by construction.
%   - BW is averaged between x and y directions. For symmetric arrays
%     these are equal; for asymmetric arrays they may differ.
%   - The mesh must have an odd number of points in both directions
%     (use forceIncludeCenter=true in acbeam.mesh.build) to guarantee
%     that the centre line passes exactly through the peak. With an odd
%     number of points N, ceil(N/2) gives the correct centre index in
%     MATLAB's 1-based indexing (equivalent to N//2 in Python's 0-based).
%
% EXAMPLE
%   array = load('array_24mics.txt');
%   mesh  = acbeam.mesh.build(cfg);
%   p     = acbeam.array.psf(array, mesh, cfg);
%   BW    = acbeam.array.beamwidth(p, mesh, cfg);
%   BW    = acbeam.array.beamwidth(p, mesh, cfg, factor=200);
%
% SEE ALSO
%   acbeam.array.psf, acbeam.mesh.build
%
% REFERENCES
%   Brooks, T.F. and Humphreys, W.M. (2006). A Deconvolution Approach for
%   the Mapping of Acoustic Sources (DAMAS). Journal of Sound and Vibration,
%   294, 856-879.

    arguments (Input)
        psf    (:,:,:) double
        mesh   struct
        cfg    (1,1) acbeam.config
        options.factor (1,1) double {mustBePositive} = 100
    end

    arguments (Output)
        BW (1,:) double
    end

    % ------------------------------------------------------------------
    % Unpack grid coordinate vectors from mesh
    % mesh.X and mesh.Y are [Ny x Nx] grids:
    %   x varies along columns → extract from first row
    %   y varies along rows    → extract from first column
    % ------------------------------------------------------------------
    x = mesh.X(1, :);    % [1 x Nx] — x coordinates along horizontal direction
    y = mesh.Y(:, 1);    % [Ny x 1] — y coordinates along vertical direction

    Nx   = mesh.gridSize(2);
    Ny   = mesh.gridSize(1);
    Nf   = numel(cfg.freqVector);
    BW   = zeros(1, Nf);

    for k = 1:Nf
        psf_k = psf(:, :, k);    % [Ny x Nx] — PSF at frequency k

        % --------------------------------------------------------------
        % Extract centre lines of the PSF
        %
        % PSF has shape [Ny x Nx]:
        %   rows    → y direction (vertical)
        %   columns → x direction (horizontal)
        %
        % Centre line along x: fix row at Ny/2 → psf_k(Ny/2, :) — [1 x Nx]
        % Centre line along y: fix col at Nx/2 → psf_k(:, Nx/2) — [Ny x 1]
        % --------------------------------------------------------------
        psf_x_line = psf_k(ceil(Ny/2),:);    % horizontal cut  [1 x Nx]
        psf_y_line = psf_k(:,ceil(Nx/2))';   % vertical cut    [1 x Ny]

        % --------------------------------------------------------------
        % Find -3dB points in x and y
        % --------------------------------------------------------------
        [BW_x1, BW_x2] = find_3dB_points(psf_x_line, x, options.factor);
        [BW_y1, BW_y2] = find_3dB_points(psf_y_line, y(:)', options.factor);

        if ~all(isfinite([BW_x1, BW_x2, BW_y1, BW_y2]))
            BW(k) = nan;
            continue
        end

        % BW = mean of x-width and y-width
        BW(k) = (abs(BW_x2 - BW_x1) + abs(BW_y2 - BW_y1)) / 2;
    end

end


% ======================================================================
function [p_left, p_right] = find_3dB_points(psf_line, coords, factor)
% FIND_3DB_POINTS  Finds the -3dB (half-power) crossing points of a PSF line.
%
%   Interpolates the PSF centre line, splits at the centre, and finds the
%   coordinate where the PSF crosses 0.5 (half-power = -3dB) on each side.
%
%   Returns:
%     p_left  : -3dB coordinate on the left  side of the main lobe  [m]
%     p_right : -3dB coordinate on the right side of the main lobe  [m]
%     Both are Inf if no crossing is found.

    % interpolate centre line for finer -3dB resolution
    coords_interp = linspace(min(coords), max(coords), numel(coords) * factor);
    psf_interp    = interp1(coords, psf_line, coords_interp, 'linear');

    % split at centre
    split_idx = floor(numel(coords_interp) / 2);
    left_coords  = coords_interp(1 : split_idx);
    right_coords = coords_interp(split_idx + 1 : end);
    left_psf     = psf_interp(1 : split_idx);
    right_psf    = psf_interp(split_idx + 1 : end);

    % -3dB on the left side: find bracketing pair around 0.5 threshold
    % ll: last point below 0.5 (moving left → centre)
    % lr: first point at or above 0.5 (moving left → centre)
    ll = left_coords(left_psf <= 0.5);
    lr = left_coords(left_psf >= 0.5);

    if isempty(ll) || isempty(lr)
        p_left = inf;
    else
        p_left = (ll(end) + lr(1)) / 2;
    end

    % -3dB on the right side: find bracketing pair around 0.5 threshold
    % rl: last point at or above 0.5 (moving centre → right)
    % rr: first point below 0.5 (moving centre → right)
    rl = right_coords(right_psf >= 0.5);
    rr = right_coords(right_psf <= 0.5);

    if isempty(rl) || isempty(rr)
        p_right = inf;
    else
        p_right = (rl(end) + rr(1)) / 2;
    end

end