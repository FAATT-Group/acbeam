function mesh = rectangular(cfg, forceIncludeCenter)
% ACBEAM.MESH.RECTANGULAR  Builds a uniform rectangular scan plane grid.
%
% USAGE
%   mesh = acbeam.mesh.rectangular(cfg, forceIncludeCenter)
%
% DESCRIPTION
%   Constructs a uniform Cartesian grid centered at (cfg.mesh.Cx, cfg.mesh.Cy)
%   with extents Lx × Ly and nominal spacing (gridx, gridy).
%
%   When forceIncludeCenter is true, the number of grid points is forced
%   to be odd in both directions so that the center point (Cx, Cy) is
%   always included in the grid. In this case the actual grid spacing
%   may differ slightly from the configured values; the true spacing is
%   stored in mesh.gridSpacing.
%
%   This function is called internally by acbeam.mesh.build and is not
%   typically invoked directly by the user.
%
% INPUT
%   cfg                (1,1) acbeam.config   configuration object
%   forceIncludeCenter (1,1) logical         force odd grid dimensions
%                                            to guarantee center point
%
% OUTPUT
%   mesh   struct   grid data with fields:
%     .X            [Ny x Nx] x-coordinates of grid points              [m]
%     .Y            [Ny x Nx] y-coordinates of grid points              [m]
%     .gridSize     [Ny Nx] number of grid points
%     .gridSpacing  [dx dy] actual grid spacing                         [m]
%     .center       [Cx Cy] scan plane center                           [m]
%     .corners      [4x2] corner coordinates (CCW from bottom-left)     [m]
%
% NOTES
%   - For spatial aliasing avoidance, grid spacing should satisfy:
%     dx <= BW / 5, where BW is the array beamwidth at the highest
%     frequency of interest. See Brooks & Humphreys (2006).
%   - GPU acceleration is not applied here as meshgrid operates on
%     small coordinate vectors; the gain would be negligible.
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.mesh.Lx    = 1.0;
%   cfg.mesh.Ly    = 1.2;
%   cfg.mesh.Cx    = 0;
%   cfg.mesh.Cy    = 0;
%   cfg.mesh.gridx = 0.04;
%   cfg.mesh.gridy = 0.04;
%   mesh = acbeam.mesh.rectangular(cfg, false);
%
% REFERENCES
%   Brooks, T.F. and Humphreys, W.M. (2006). A Deconvolution Approach for
%   the Mapping of Acoustic Sources (DAMAS) determined from phased
%   microphone arrays. Journal of Sound and Vibration, 294, 856-879.
%
% SEE ALSO
%   acbeam.mesh.build

    arguments (Input)
        cfg                (1,1) acbeam.config
        forceIncludeCenter (1,1) logical
    end

    % ------------------------------------------------------------------
    % Build coordinate vectors from center + extents
    % ------------------------------------------------------------------
    x0 = cfg.mesh.Cx - cfg.mesh.Lx / 2;
    y0 = cfg.mesh.Cy - cfg.mesh.Ly / 2;

    x = x0 : cfg.mesh.gridx : x0 + cfg.mesh.Lx;
    y = y0 : cfg.mesh.gridy : y0 + cfg.mesh.Ly;

    gridx = cfg.mesh.gridx;
    gridy = cfg.mesh.gridy;

    % ------------------------------------------------------------------
    % Force odd number of points so center is always a grid node
    % ------------------------------------------------------------------
    if forceIncludeCenter
        nx = numel(x);
        ny = numel(y);

        if mod(nx, 2) == 0, nx = nx + 1; end
        if mod(ny, 2) == 0, ny = ny + 1; end

        % Keep grid spacing constant and adjust limits symmetrically around Cx/Cy
        half_x = ((nx - 1) / 2) * gridx;
        half_y = ((ny - 1) / 2) * gridy;
        
        x = cfg.mesh.Cx - half_x : gridx : cfg.mesh.Cx + half_x;
        y = cfg.mesh.Cy - half_y : gridy : cfg.mesh.Cy + half_y;
    end

    % ------------------------------------------------------------------
    % Build 2D grid
    % ------------------------------------------------------------------
    [X, Y] = meshgrid(x, y);

    % ------------------------------------------------------------------
    % Assemble output struct
    % ------------------------------------------------------------------
    mesh.X           = X;
    mesh.Y           = Y;
    mesh.gridSize    = size(X);                        % [Ny Nx]
    mesh.gridSpacing = [gridx gridy];                  % actual spacing [m]
    mesh.center      = [cfg.mesh.Cx, cfg.mesh.Cy];    % [m]
    mesh.corners     = [x0,                y0;         % bottom-left
                        x0 + cfg.mesh.Lx,  y0;         % bottom-right
                        x0 + cfg.mesh.Lx,  y0 + cfg.mesh.Ly;  % top-right
                        x0,                y0 + cfg.mesh.Ly];  % top-left

end