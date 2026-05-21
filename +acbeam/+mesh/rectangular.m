function mesh = rectangular(cfg, forceIncludeCenter)
    arguments (Input)
        cfg acbeam.config
        forceIncludeCenter logical
    end

    x0 = cfg.mesh.Cx - cfg.mesh.Lx/2;
    x = x0:cfg.mesh.gridx:x0+cfg.mesh.Lx;
    y0 = cfg.mesh.Cy - cfg.mesh.Ly/2;
    y = y0:cfg.mesh.gridy:y0+cfg.mesh.Ly;

    mesh.gridSpacing = [cfg.mesh.gridx cfg.mesh.gridy];
    
    if forceIncludeCenter
        nx = length(x);
        ny = length(y);

        if mod(nx,2) == 0
            nx = nx + 1;
        end
        
        if mod(ny,2) == 0
            ny = ny + 1;
        end

        x = linspace(x0, x0 + cfg.mesh.Lx, nx);
        y = linspace(y0, y0 + cfg.mesh.Ly, ny);

        gridx = mean(diff(x));
        gridy = mean(diff(y));

        mesh.gridSpacing = [gridx gridy];
    end



    [X, Y] = meshgrid(x, y);
    mesh.X = X;
    mesh.Y = Y;
    mesh.gridSize = size(X);
    mesh.corners = [x0, y0; 
                    x0 + cfg.mesh.Lx, y0; 
                    x0 + cfg.mesh.Lx, y0 + cfg.mesh.Ly; 
                    x0, y0 + cfg.mesh.Ly];
    mesh.center = [cfg.mesh.Cx, cfg.mesh.Cy];
end