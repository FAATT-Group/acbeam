function G = steering_maincode(array, mesh, cfg)

    z   = cfg.mesh.z;
    c   = cfg.physics.c;
    Ma  = cfg.physics.Mach;
    f   = cfg.freqVector;

    X = mesh.X(:);
    Y = mesh.Y(:);

    M     = size(array,1);
    Ngrid = numel(X);
    Nf    = numel(f);

    G = zeros(M,Ngrid,Nf);

    for n = 1:Ngrid

        x = X(n);
        y = Y(n);

        % -----------------------------
        % Referência (array center)
        % -----------------------------
        ro = sqrt(x^2 + (1-Ma^2)*(y^2 + z^2));

        To = (-Ma*x + ro)/((1-Ma^2)*c);

        % -----------------------------
        % Grid -> microfones
        % -----------------------------
        dx = x - array(:,1);
        dy = y - array(:,2);
        dz = z - array(:,3);

        R = sqrt(dx.^2 + (1-Ma^2)*(dy.^2 + dz.^2));

        T = (-Ma*dx + R)/((1-Ma^2)*c);

        amplitude = ro ./ R;
        phase     = T - To;

        for k = 1:Nf
            G(:,n,k) = amplitude .* exp(-1i*2*pi*f(k).*phase);
        end

    end

end