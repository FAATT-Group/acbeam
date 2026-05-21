function psf = psf(array,mesh,cfg, options)
%PSF Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    array (:, :) double 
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
Z = cfg.z;


frequency = cfg.freqVector;

grid_center = [0 0 z];
mesh_center = [mesh.center z];
grid_points = [X Y z*ones(size(X))];


% Microphone position vector relative to the mesh center (reference) [m]
r_mt = vecnorm(repmat(mesh_center,nmics,1) - mic_pos,2,2);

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
mic_expanded = reshape(array,1,size(array,1),size(array,2);    % Insert new axis at position 0: (1, M, 3)

% Compute distances for all grid points and all microphones at once
% Each element r_mn[i,j] = distance from grid_point[i] to microphone[j]
% Shape: (num_grid_points, num_mics)
r_mn = jnp.linalg.norm(grid_expanded - mic_ex

end