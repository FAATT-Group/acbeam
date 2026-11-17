function [CSM, refSpec, fvec] = line(array, startPoint, endPoint, freqVector, options)
% ACBEAM.SYNTHETIC.LINE Generate Cross-Spectral Matrix (CSM) for an acoustic line source
%
%   [CSM, refSpec, fvec] = acbeam.synthetic.line(array, startPoint, endPoint, freqVector)
%   [CSM, refSpec, fvec] = acbeam.synthetic.line(array, startPoint, endPoint, freqVector, Name=Value)
%
%   Computes the synthetic Cross-Spectral Matrix (CSM) of an acoustic line
%   source discretized into multiple point monopoles, following the analytical
%   formulation of Amaral et al. (2019) and Cavalieri & Agarwal (2014).
%
%   Inputs (all mandatory):
%       array       - [M x 3] Microphone positions [m]
%       startPoint  - [1 x 3] 3D coordinates of line start [x y z] [m]
%       endPoint    - [1 x 3] 3D coordinates of line end   [x y z] [m]
%       freqVector  - [1 x Nf] or [Nf x 1] Frequency vector [Hz]
%
%   Name-Value Options:
%       numSources        - Number of discretized point sources (default: 10000)
%       coherence         - "incoherent", "coherent", or "partial" (default: "incoherent")
%       coherenceLength   - Spatial coherence decay length L_c in meters for "partial" (default: 0.0)
%       coherenceModel    - "gaussian" (Cavalieri & Agarwal, 2014) or "exponential" (Corcos, 1964)
%                           (default: "gaussian")
%       normalizationMode - "power_sum" (trace/diagonal normalized by 1/J) or "coherent_sum"
%                           (normalized by sum(Gamma, 'all')) (default: "power_sum")
%       amplitude         - Total source spectral amplitude S_total(f) in Pa (default: 1.0).
%                           Discretized monopoles are normalized by 1/sqrt(J) (incoherent)
%                           or 1/J (coherent) so that total integrated source power
%                           is invariant to discretization density J.
%       speedOfSound      - Speed of sound in m/s (default: 343.0)
%       use_gpu           - Enable GPU acceleration via gpuArray (default: false)
%       gather            - Return CSM to host memory if using GPU (default: true)
%
%   Outputs:
%       CSM     - [M x M x Nf] Synthetic Cross-Spectral Matrix [Pa^2/Hz]
%       refSpec - [1 x Nf] Ground-truth reference spectrum at array center [dB/Hz]
%       fvec    - [1 x Nf] Frequency vector [Hz]
%
%   References:
%       Amaral, F. R., Pagani Jr, C. C., & Medeiros, M. A. F. (2019). Applied Acoustics, 156, 336-350.
%       Cavalieri, A. V. G., & Agarwal, A. (2014). AIAA Journal, 52(5), 984-994.
%       Cavalieri, A. V. G., Jordan, P., & Lesshafft, L. (2019). Applied Mechanics Reviews, 71(2), 020802.

arguments
    array (:, 3) double
    startPoint (1, 3) double
    endPoint (1, 3) double
    freqVector (1, :) double {mustBeNonempty, mustBeNumeric}
    options.numSources (1, 1) {mustBePositive, mustBeInteger} = 10000
    options.coherence (1, 1) string {mustBeMember(options.coherence, ["incoherent", "coherent", "partial"])} = "incoherent"
    options.coherenceLength (1, 1) double {mustBeNonnegative} = 0.0
    options.coherenceModel (1, 1) string {mustBeMember(options.coherenceModel, ["gaussian", "exponential"])} = "gaussian"
    options.normalizationMode (1, 1) string {mustBeMember(options.normalizationMode, ["power_sum", "coherent_sum"])} = "power_sum"
    options.amplitude (1, :) double = 1.0
    options.speedOfSound (1, 1) double {mustBePositive} = 343.0
    options.use_gpu (1, 1) logical = false
    options.gather (1, 1) logical = true
end

% Determine GPU usage
use_gpu = options.use_gpu;
if use_gpu
    try
        g = gpuArray.ones(1, 1); %#ok<NASGU>
    catch ME
        warning('[acbeam.synthetic.line] GPU unavailable: %s. Falling back to CPU.', ME.message);
        use_gpu = false;
    end
end

% Extract geometry & frequency parameters
M = size(array, 1);
c = options.speedOfSound;
fvec = freqVector(:).'; % Ensure row vector [1 x Nf]
Nf = numel(fvec);
J = options.numSources;

assert(all(fvec >= 0) && all(isfinite(fvec)), ...
    '[acbeam.synthetic.line] freqVector must contain non-negative, finite frequencies.');
assert(isscalar(options.amplitude) || numel(options.amplitude) == Nf, ...
    '[acbeam.synthetic.line] options.amplitude must be a scalar or a vector with length matching freqVector (%d elements). Got %d elements.', ...
    Nf, numel(options.amplitude));

% =========================================================================
% STEP 1: Discretize the line source in 3D space (r_oj [J x 3])
% =========================================================================
r_oj = zeros(J, 3);
for dim = 1:3
    r_oj(:, dim) = linspace(startPoint(dim), endPoint(dim), J);
end

% =========================================================================
% STEP 2: Compute Euclidean distances
%   r_0j : Distance from each source j to array origin [0, 0, 0] ([J x 1])
%   r_mj : Distance from each source j to each microphone m ([J x M])
% =========================================================================
r_0j = sqrt(sum(r_oj.^2, 2)); % [J x 1]

r_mj = zeros(J, M);
for m = 1:M
    r_mj(:, m) = sqrt(sum((r_oj - array(m, :)).^2, 2));
end

% =========================================================================
% STEP 3: Prepare propagation matrices [M x J] and spatial coherence matrix
%   G_{m,j}(f) = (r_0j / r_mj) * exp(-j * (2*pi*f/c) * (r_mj - r_0j))
%   CSM_{m,m'}(f) = E[p_m(f) * p_{m'}^*(f)] = (G * Q * G^H)_{m,m'}
% =========================================================================
amp   = (r_0j ./ r_mj).';                 % [M x J] geometric spreading ratio
phase = (2 * pi / c) * (r_mj - r_0j).';   % [M x J] relative propagation delay

if use_gpu
    amp   = gpuArray(amp);
    phase = gpuArray(phase);
    CSM   = gpuArray.zeros(M, M, Nf);
else
    CSM   = zeros(M, M, Nf);
end

coh_mode = options.coherence;
Lc = options.coherenceLength;

if coh_mode == "partial"
    assert(Lc > 0 && isfinite(Lc), ...
        '[acbeam.synthetic.line] For coherence="partial", options.coherenceLength (Lc) must be positive and finite.');
    vec_line = r_oj - r_oj(1, :);
    s_coord  = sqrt(sum(vec_line.^2, 2)); % [J x 1] curvilinear coordinate along the line
    if use_gpu
        s_coord = gpuArray(s_coord);
    end
    delta_s = abs(s_coord - s_coord.');   % [J x J] inter-source separation |y_i - y_k|
    
    if options.coherenceModel == "gaussian"
        Gamma = exp(-(delta_s ./ Lc).^2);
    else
        Gamma = exp(-(delta_s ./ Lc));
    end
    
    if options.normalizationMode == "power_sum"
        Gamma_norm = Gamma / J;
    else
        Gamma_norm = Gamma / sum(Gamma, 'all');
    end
end

% =========================================================================
% STEP 4: Assemble CSM across frequencies
% =========================================================================
for k = 1:Nf
    f = fvec(k);
    if isscalar(options.amplitude)
        S_tot = options.amplitude;
    else
        S_tot = options.amplitude(k);
    end
    
    % Complex transfer matrix G: [M x J]
    G = amp .* exp(-1j * f * phase);
    
    if coh_mode == "incoherent"
        % Incoherent (Lc -> 0): C = (|S_tot|^2 / J) * G * G^H
        P = (S_tot / sqrt(J)) .* G; % [M x J]
        CSM(:, :, k) = P * P';
    elseif coh_mode == "coherent"
        % Fully coherent (Lc -> inf): C = P_tot * P_tot^H
        P_tot = (S_tot / J) .* sum(G, 2); % [M x 1]
        CSM(:, :, k) = P_tot * P_tot';
    else
        % Partially coherent (0 < Lc < inf): C = |S_tot|^2 * G * Gamma_norm * G^H
        CSM(:, :, k) = (abs(S_tot)^2) .* (G * Gamma_norm * G');
    end
end

if use_gpu && options.gather
    CSM = gather(CSM);
end

% =========================================================================
% STEP 5: Compute Theoretical Reference Spectrum (Ground-Truth)
%   refSpec [1 x Nf] = 10 * log10( |S_total(f)|^2 / p_ref^2 ) in [dB/Hz]
%   where p_ref = 20e-6 Pa
% =========================================================================
p_ref = 20e-6;

if isscalar(options.amplitude)
    Sk2 = (abs(options.amplitude)^2) * ones(1, Nf);
else
    Sk2 = abs(options.amplitude(:).').^2;
end

refSpec = 10 * log10( Sk2 / (p_ref^2) );

end
