function [CSM_k, H_k] = preprocess(CSM_k, H_k, cfg)
% ACBEAM.CSM.PREPROCESS  Applies the configured CSM/steering preprocessing.
%
% USAGE
%   [CSM_k, H_k] = acbeam.csm.preprocess(CSM_k, H_k, cfg)
%
% DESCRIPTION
%   Applies, in this order:
%     1. Coherence weighting of the steering vector (cfg.proc.CW). The
%        weights are computed from the CSM BEFORE diagonal removal.
%     2. CSM diagonal removal (cfg.proc.DiagonalRemove).
%     3. Hard-wall correction (cfg.proc.HardWall): CSM scaled by 10^(-0.6),
%        i.e. -6 dB for an array flush-mounted on a reflecting wall.
%   Works on CPU arrays and gpuArrays, for one frequency [M x M] or a batch
%   [M x M x nf]. Methods that need a different treatment of the CSM (e.g.
%   keeping the diagonal) should not call this function, or call the
%   individual steps directly.
%
% INPUT
%   CSM_k  [M x M x nf]       cross-spectral matrix slice
%   H_k    [M x Ngrid x nf]   steering vectors for the same frequencies
%   cfg    (1,1) acbeam.config
%
% OUTPUT
%   CSM_k  [M x M x nf]       preprocessed CSM
%   H_k    [M x Ngrid x nf]   (weighted) steering vectors
%
% SEE ALSO
%   acbeam.csm.coherenceWeighting, acbeam.csm.diagRemove

    if cfg.proc.CW
        H_k = H_k .* acbeam.csm.coherenceWeighting(CSM_k);
    end

    if cfg.proc.DiagonalRemove
        CSM_k = acbeam.csm.diagRemove(CSM_k);
    end

    DC = 1;
    if cfg.proc.HardWall
        DC = 10^(-0.6);
    end
    CSM_k = CSM_k .* DC;
end
