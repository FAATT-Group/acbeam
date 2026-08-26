function weight = coherenceWeighting(CSM_k)
% ACBEAM.CSM.COHERENCEWEIGHTING  Computes coherence-based array shading weights.
%
% USAGE
%   weight = acbeam.csm.coherenceWeighting(CSM_k)
%
% DESCRIPTION
%   Computes a per-microphone weighting vector based on the mean coherence
%   of each microphone with all others. Microphones that are poorly coherent
%   with the array (e.g. due to boundary-layer turbulence in closed wind
%   tunnels) receive lower weights, reducing their contribution to the
%   beamforming output.
%
%   The coherence between microphones i and j at frequency k is:
%
%     gamma²_ij(k) = |CSM_ij(k)|² / ( CSM_ii(k) * CSM_jj(k) )
%
%   The weight for microphone i is the mean coherence with all other M-1
%   microphones (diagonal excluded):
%
%     w_i(k) = (1/(M-1)) * sum_{j≠i} gamma²_ij(k)
%
%   This follows the array shading methodology of Amaral et al. (2019),
%   which progressively down-weights outer ring microphones at higher
%   frequencies where boundary-layer coherence loss is greatest.
%
% INPUT
%   CSM_k   (:,:,:) {mustBeNumeric}   cross-spectral matrix
%                                      [M x M]    for a single frequency
%                                      [M x M x Nf] for multiple frequencies
%                                      Compatible with gpuArray inputs.
%
% OUTPUT
%   weight  {mustBeNumeric}   coherence-based weight vector
%                              [M x 1]    if input is [M x M]
%                              [M x 1 x Nf] if input is [M x M x Nf]
%                              Values in [0, 1]. Higher = more coherent.
%
% NOTES
%   - The diagonal of the coherence matrix is removed before averaging,
%     since gamma²_ii = 1 by definition and would bias the mean upward.
%   - The coherence matrix is computed in fully vectorized form using
%     outer products of the CSM diagonal — no explicit loops over (i,j).
%   - Compatible with gpuArray: allocates 'like' CSM_k to stay on device.
%   - Applied to the steering vector H_k inside the beamforming loop:
%       H_k = H_k .* weight;   where weight is broadcast over grid points
%
% EXAMPLE
%   CSM_k  = acbeam.csm.load(run_file, cfg, k=k);       % [M x M]
%   w_k    = acbeam.csm.coherenceWeighting(CSM_k);       % [M x 1]
%   H_k    = H(:,:,k) .* w_k;                            % weighted steering
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.csm.diagRemove
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.
%
%   Amaral, F.R., et al. (2018). Slat noise from an MD30P30N airfoil at
%   extreme angles of attack. AIAA Journal, 56(3), 964-978.

    arguments (Input)
        CSM_k (:,:,:) {mustBeNumeric}
    end

    arguments (Output)
        weight {mustBeNumeric}
    end

    M  = size(CSM_k, 1);    % number of microphones
    Nf = size(CSM_k, 3);    % number of frequencies (1 for single slice)

    % ------------------------------------------------------------------
    % Coherence matrix — fully vectorized
    %
    %   gamma²(i,j,k) = |CSM(i,j,k)|² / ( CSM(i,i,k) * CSM(j,j,k) )
    %
    % diag_k: [M x 1 x Nf] — auto-powers for each mic and frequency
    % outer product diag_k * diag_k': [M x M x Nf] — denominator
    % ------------------------------------------------------------------
    if Nf == 1
        diag_k = reshape(real(diag(CSM_k)), M, 1, 1);
    else
        lin_diag = (1:(M + 1):(M * M))';
        page_offsets = (0:(Nf - 1)) * (M * M);
        diag_k = reshape(real(CSM_k(lin_diag + page_offsets)), M, 1, Nf);
    end

    denominator  = diag_k .* permute(diag_k, [2 1 3]);              % [M x M x Nf]
    micCoherence = abs(CSM_k) .^ 2 ./ (denominator + eps('like', CSM_k)); % [M x M x Nf]

    % ------------------------------------------------------------------
    % Remove diagonal (gamma²_ii = 1 by definition — excluded from mean)
    % ------------------------------------------------------------------
    micCoherence = acbeam.csm.diagRemove(micCoherence);

    % ------------------------------------------------------------------
    % Mean coherence per microphone over all other M-1 microphones
    %
    %   w_i = (1/(M-1)) * sum_{j≠i} gamma²_ij
    %
    % sum over dim 2 (columns) → [M x 1 x Nf] (or [M x 1] if Nf=1)
    % ------------------------------------------------------------------
    if M > 1
        weight = sum(micCoherence, 2) / (M - 1);
    else
        weight = ones(1, 1, Nf, 'like', CSM_k);
    end

    if Nf == 1
        weight = reshape(weight, M, 1);
    end
end