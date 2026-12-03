function mesh = build(cfg)
% ACBEAM.MESH.BUILD  Builds the scan plane grid for beamforming.
%
% USAGE
%   mesh = acbeam.mesh.build(cfg)
%
% DESCRIPTION
%   Constructs the 2D scan plane grid based on the geometry defined in
%   cfg.mesh. The grid type is controlled by cfg.mesh.type, which can
%   be a string identifier for a built-in grid or a function handle for
%   a custom implementation.
%
%   Built-in types:
%     'rectangular'   uniform Cartesian grid (default)
%
%   Custom types:
%     @myMeshFn       function handle with signature:
%                     mesh = myMeshFn(cfg, forceIncludeCenter)
%
% INPUT
%   cfg   (1,1) acbeam.config   configuration object
%                               relevant fields:
%                                 cfg.mesh.type               grid type
%                                 cfg.mesh.Lx, Ly             scan plane extents    [m]
%                                 cfg.mesh.Cx, Cy             scan plane center     [m]
%                                 cfg.mesh.gridx, gridy       grid spacing          [m]
%                                 cfg.mesh.forceIncludeCenter force center point
%
% OUTPUT
%   mesh   struct   grid data structure with fields:
%     .X            [Ny x Nx] x-coordinates of grid points              [m]
%     .Y            [Ny x Nx] y-coordinates of grid points              [m]
%     .gridSize     [Ny Nx] number of grid points in each direction
%     .gridSpacing  [dx dy] actual grid spacing (may differ from cfg
%                   when forceIncludeCenter=true)                        [m]
%     .center       [Cx Cy] scan plane center                           [m]
%     .corners      [4x2] corner coordinates of the scan plane          [m]
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.mesh.Lx    = 1.0;
%   cfg.mesh.Ly    = 1.2;
%   cfg.mesh.gridx = 0.04;
%   cfg.mesh.gridy = 0.04;
%   cfg.mesh.z     = 1.22;
%   mesh = acbeam.mesh.build(cfg);
%
%   % custom mesh via function handle
%   cfg.mesh.type = @myCustomMesh;
%   mesh = acbeam.mesh.build(cfg);
%
% SEE ALSO
%   acbeam.mesh.rectangular, acbeam.steering.monopole

    arguments (Input)
        cfg (1,1) acbeam.config
    end

    arguments (Output)
        mesh struct
    end

    type = cfg.mesh.type;

    if ischar(type) || isstring(type)
        switch type
            case 'rectangular'
                mesh = acbeam.mesh.rectangular(cfg, cfg.mesh.forceIncludeCenter);
            otherwise
                error('[acbeam.mesh.build] Unknown mesh type: "%s".\n  Available: "rectangular" or a function handle.', type);
        end
    elseif isa(type, 'function_handle')
        % user-supplied mesh function — must follow signature: mesh = fn(cfg, forceIncludeCenter)
        mesh = type(cfg, cfg.mesh.forceIncludeCenter);
    else
        error('[acbeam.mesh.build] cfg.mesh.type must be a string or function handle. Got: %s', class(type));
    end

end