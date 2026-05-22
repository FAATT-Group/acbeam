function psf = psf(array,mesh,cfg, options)
%PSF Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    array (:, :) double % microphones position [m]
    mesh struct
    cfg acbeam.config
    options.saveFile logical = false
end

arguments (Output)
    psf
end
saveFile = options.saveFile;

nmics = size(array,1);

X = mesh.X(:);
Y = mesh.Y(:);
z = cfg.mesh.z;

sound_speed = cfg.physics.c;
frequency = cfg.freqVector;

grid_center = [0 0 z];
mesh_center = [mesh.center z];
grid_points = [X Y z*ones(size(X))];


% Microphone position vector relative to the mesh center (reference) [m]
r_mt = vecnorm(repmat(mesh_center,nmics,1) - array,2,2)';                   % must be a row vector

% MATRIX EXPANSION FOR BROADCASTING
% Original shapes:
%   grid_points:  (num_grid_points, 3)         - all grid point coordinates
%   mic_pos:  (num_mics, 3)                - all microphone coordinates

% After expansion (add new dimension for broadcasting):
%   grid_expanded: (num_grid_points, 1, 3)     - reshape grid_points to broadcast along mic dimension
%   mic_expanded:  (1, num_mics, 3)            - reshape mic_pos_jax to broadcast along grid dimension

% When we subtract: grid_expanded - mic_expanded
%   Result shape: (num_grid_points, num_mics, 3) [automatic broadcasting!]
%   This creates a 3D array where element [i,j,:] = grid_point[i] - microphone[j]
grid_expanded = reshape(grid_points, size(grid_points,1),1, size(grid_points,2));    % Insert new axis at position 1: (N, 1, 3)
mic_expanded = reshape(array,1,size(array,1),size(array,2));    % Insert new axis at position 0: (1, M, 3)

% Compute distances for all grid points and all microphones at once
% Each element r_mn[i,j] = distance from grid_point[i] to microphone[j]
% Shape: (num_grid_points, num_mics)
r_mn = vecnorm(grid_expanded - mic_expanded,2,3);


% VECTORIZED PSF COMPUTATION USING (lembrar de usar pagefun no caso com
% gpu)
omega = 2*pi*frequency;
psf = zeros(mesh.gridSize(1)*mesh.gridSize(2), length(omega));

for k=1:length(omega)
    omega_k = omega(k);
    psf(:,k) = psf_f(omega_k, r_mt, r_mn,sound_speed);
end

psf = reshape(psf, [mesh.gridSize, length(omega)]);


end

function psf_f = psf_f(omega,r_mt,r_mn, sound_speed)
    arguments
        omega double
        r_mt (:,:) double
        r_mn (:,:) double
        sound_speed double
    end

    % Transfer function relative to the mesh center (reference)
    Gt = exp(-1i*omega*r_mt/sound_speed);
    Gt_H = Gt';                                                             % Hermitian
    
    % Transfer function between grid point n and each microphone
    Gn =  exp(-1i*omega*r_mn/sound_speed);

    % Normalize 
    Gt_norm = norm(Gt);
    Gn_norm = vecnorm(Gn,2,2);

    % Point spread function
    psf_f = abs((Gn./Gn_norm) * (Gt_H./Gt_norm)).^2;
end