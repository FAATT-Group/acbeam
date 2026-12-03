function CSM_k = diagRemove(CSM_k)
% ACBEAM.CSM.DIAGREMOVE  Removes the main diagonal of a cross-spectral matrix.
%
% USAGE
%   CSM_k = acbeam.csm.diagRemove(CSM_k)
%
% DESCRIPTION
%   Zeros the main diagonal of the CSM, which corresponds to the
%   auto-power spectra of each microphone. Removing the diagonal
%   suppresses incoherent noise contributions (e.g. electronic noise,
%   self-noise) that are uncorrelated between microphones, improving
%   the signal-to-noise ratio of the beamforming map.
%
%   The operation is performed as an element-wise multiplication with
%   the off-diagonal mask (1 - eye), which is equivalent to but faster
%   than diag(diag(CSM)) for large matrices, as it avoids intermediate
%   vector allocations and is fully vectorized.
%
% INPUT
%   CSM_k   (:,:,:) double   cross-spectral matrix for a frequency
%                          slice [M x M x Nf], may be complex
%
% OUTPUT
%   CSM_k  (:,:,:) double   CSM with main diagonal zeroed [M x M x Nf]
%
% NOTES
%   - Call this function inside the beamforming frequency loop, after
%     loading each frequency slice with acbeam.csm.load.
%   - Only applied when cfg.proc.DiagonalRemove = 1.
%   - Compatible with gpuArray inputs — no gather required before calling.
%
% EXAMPLE
%   CSM_k = acbeam.csm.load('data/run01.mat', cfg, k=k);
%   CSM_k = acbeam.csm.diagRemove(CSM_k);
%
% SEE ALSO
%   acbeam.csm.build, acbeam.csm.load, acbeam.csm.coherenceWeighting

    arguments (Input)
        CSM_k (:,:,:) {mustBeNumeric}   % [M x M] cross-spectral matrix (complex)
    end

    arguments (Output)
        CSM_k (:,:,:) {mustBeNumeric}
    end

    % Element-wise removal of the main diagonal.
    % Equivalent to CSM_k - diag(diag(CSM_k)) but avoids intermediate
    % allocations — faster for large M and compatible with gpuArray.
    CSM_k = CSM_k .* (1 - eye(size(CSM_k, 1), 'like', CSM_k));

end