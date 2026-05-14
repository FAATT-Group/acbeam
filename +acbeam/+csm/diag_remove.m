function CSM_krd = diag_remove(CSM_k)
%REMOVE_DIAGONAL Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    CSM_k (:, :) double
end

arguments (Output)
    CSM_krd
end
CSM_krd = CSM_k - eye(size(CSM_k)).*CSM_k;
end