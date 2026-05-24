function h = monopole(array,mesh, cfg)
%MONOPOLE Summary of this function goes here
%   NOTES: 
%       - Using broadcasting to operate over all frequencys. For high
%       number of frequency this procedure can be out of memory. A
%       sugestion on further implementations is use the broacasting by
%       blocks of frequency.
    arguments (Input)
        array (:,3) double
        mesh struct
        cfg acbeam.config
    end
    
    arguments (Output)
        h (:,:,:) {mustBeNumeric}
    end
    % ------------------------------------------------------------------
    % Unpack parameters
    % ------------------------------------------------------------------
    M           = size(array, 1);         % number of microphones
    z           = cfg.mesh.z;             % array-to-scan-plane distance  [m]
    c           = cfg.physics.c;          % speed of sound                [m/s]
    Ma          = cfg.physics.Mach;       % mach number
    frequency   = cfg.freqVector;         % [1 x Nf]                      [Hz]
    Nf          = numel(frequency);

    % Flatten grid — shape [Ngrid x 1]
    X = mesh.X(:);
    Y = mesh.Y(:);
    Ngrid = numel(X);
    Z = z*ones(Ngrid,1);
    % Use gpu
    if cfg.compute.use_gpu
        frequency = gpuArray(frequency);
        X = gpuArray(X);
        Y = gpuArray(Y);
        Z = gpuArray(Z);
    end

    % ------------------------------------------------------------------
    % Grid points matrix — shape [Ngrid x 3]
    % Each row: [x_n, y_n, z] coordinates of one scan plane point
    % ------------------------------------------------------------------
    grid_points = [X, Y, Z];
    
    % Distance of each mesh point from origin
    r_on = vecnorm(grid_points,2,2); 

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

    % Convective correction
    den = (1-Ma.^2)/c;

    sinTheta_on = sqrt(r_on.^2 - grid_points(:,1).^2)./r_on;
    R_on = r_on.*sqrt(1-Ma^2.*sinTheta_on.^2);
    t0 = (-Ma.*grid_points(:,1) + R_on)/den;
    
    x_mn = grid_points(:,1) - array(:,1)';
    sinTheta_mn = sqrt(r_mn.^2 - x_mn.^2)./r_mn;
    R_mn = r_mn.*sqrt(1 - Ma^2.*sinTheta_mn.^2);
    te = (-Ma.*x_mn +R_mn)./den;


    % Compute Amplitude and phase
    A = (R_on./R_mn).';             % [Ngrid x M] -> [M x Ngrid]: regular transpose
    phase = (te - t0).';            % [Ngrid x M] -> [M x Ngrid]: regular transpose
    
    % Compute normalization
    sum1 = sum(A, 1);             % [1 x Ngrid]
    sum2 = sum(A .* sum1,1);      % [1 x Ngrid]
    norm = sqrt(sum2);            % [1 x Ngrid] - normalization factor 
        
    % Compute omega
    omega = 2*pi*frequency;
    
    % Compute Steering vector by implicit broadcasting
    expTerm = exp(-1j* phase(:,:,1) .* reshape(omega,1,1,[]));
    h = A.* expTerm./reshape(norm,1, Ngrid, 1); %[M x Ngrid x Nf]
end