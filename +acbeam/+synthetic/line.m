function [CSM, refSpec, fvec] = line(array, startPoint, endPoint, freqVector, options)
% ACBEAM.SYNTHETIC.LINE Generate Cross-Spectral Matrix (CSM) for an acoustic line source
%
%   [CSM, refSpec, fvec] = acbeam.synthetic.line(array, startPoint, endPoint, freqVector)
%   [CSM, refSpec, fvec] = acbeam.synthetic.line(array, startPoint, endPoint, freqVector, Name=Value)
%
%   Computes the synthetic Cross-Spectral Matrix (CSM) of an acoustic line
%   source discretized into multiple point monopoles, following the analytical
%   formulation of Amaral (2018, 2019).
%
%   Inputs (all mandatory):
%       array       - [M x 3] Microphone positions [m]
%       startPoint  - [1 x 3] 3D coordinates of line start [x y z] [m]
%       endPoint    - [1 x 3] 3D coordinates of line end   [x y z] [m]
%       freqVector  - [1 x Nf] or [Nf x 1] Frequency vector [Hz]
%
%   Name-Value Options:
%       numSources   - Number of discretized point sources (default: 10000)
%       coherence    - "incoherent" (broadband turbulence) or "coherent" (tonal) (default: "incoherent")
%       amplitude    - Total source spectral amplitude S_total(f) in Pa (default: 1.0).
%                      Discretized monopoles are normalized by 1/sqrt(J) (incoherent)
%                      or 1/J (coherent) so that total integrated source power
%                      is invariant to discretization density J.
%       speedOfSound - Speed of sound in m/s (default: 343.0)
%       use_gpu      - Enable GPU acceleration via gpuArray (default: false)
%       gather       - Return CSM to host memory if using GPU (default: true)
%
%   Outputs:
%       CSM     - [M x M x Nf] Synthetic Cross-Spectral Matrix [Pa^2/Hz]
%       refSpec - [1 x Nf] Ground-truth reference spectrum at array center [dB/Hz]
%       fvec    - [1 x Nf] Frequency vector [Hz]
%
%   Reference:
%       Amaral, F. R. (2019). Slat aeroacoustic experiments in closed-section
%       wind-tunnel. PhD Thesis, EESC-USP.
%       Amaral, F. R., Pagani Jr, C. C., & Medeiros, M. A. F. (2019). Applied Acoustics.

arguments
    array (:, 3) double
    startPoint (1, 3) double
    endPoint (1, 3) double
    freqVector (1, :) double {mustBeNonempty, mustBeNumeric}
    options.numSources (1, 1) {mustBePositive, mustBeInteger} = 10000
    options.coherence (1, 1) string {mustBeMember(options.coherence, ["incoherent", "coherent"])} = "incoherent"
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
% PASSO 1: Discretizar a linha de fontes no espaço 3D (r_oj [J x 3])
% =========================================================================
r_oj = zeros(J, 3);
for dim = 1:3
    r_oj(:, dim) = linspace(startPoint(dim), endPoint(dim), J);
end

% =========================================================================
% PASSO 2: Calcular distâncias euclidianas
%   r_0j : Distância de cada fonte ao centro do arranjo [0, 0, 0] (tamanho [J x 1])
%   r_mj : Distância de cada fonte a cada microfone m (tamanho [J x M])
% =========================================================================
r_0j = sqrt(sum(r_oj.^2, 2)); % [J x 1]

r_mj = zeros(J, M);
for m = 1:M
    r_mj(:, m) = sqrt(sum((r_oj - array(m, :)).^2, 2));
end

% =========================================================================
% PASSO 3 & 4: Inicializar e montar a CSM (aceleração via CPU/GPU)
% =========================================================================
amp   = r_0j ./ r_mj;                    % [J x M] razão geométrica de divergência
phase = (2 * pi / c) * (r_mj - r_0j);    % [J x M] atraso relativo de propagação

if use_gpu
    amp   = gpuArray(amp);
    phase = gpuArray(phase);
    CSM   = gpuArray.zeros(M, M, Nf);
else
    CSM   = zeros(M, M, Nf);
end

is_incoherent = (options.coherence == "incoherent");

% Normalization factor ensuring discretization-invariance:
%   Incoherent: S_j = S_total / sqrt(J)  --> sum_j |S_j|^2 = |S_total|^2
%   Coherent:   S_j = S_total / J        --> |sum_j S_j|^2 = |S_total|^2
if is_incoherent
    normFactor = 1 / sqrt(J);
else
    normFactor = 1 / J;
end

for k = 1:Nf
    f = fvec(k);
    if isscalar(options.amplitude)
        Sk = options.amplitude * normFactor;
    else
        Sk = options.amplitude(k) * normFactor;
    end
    
    % Matriz de pressão complexa: [J x M]
    P = (Sk .* amp) .* exp(-1j * f * phase);
    
    if is_incoherent
        % Incoerente: soma dos produtos cruzados das fontes pontuais
        CSM(:, :, k) = P' * P;
    else
        % Coerente: superposição linear das pressões
        P_tot = sum(P, 1); % [1 x M]
        CSM(:, :, k) = P_tot' * P_tot;
    end
end

if use_gpu && options.gather
    CSM = gather(CSM);
end

% =========================================================================
% PASSO 5: Calcular o Espectro Teórico de Referência (Ground-Truth)
%   refSpec [1 x Nf] = 10 * log10( |S_total(f)|^2 / p_ref^2 ) em [dB/Hz]
%   onde p_ref = 20e-6 Pa
%   A potência total integrada é independente da discretização J:
%     Incoerente: sum_j |S_total / sqrt(J)|^2 = J * (|S_total|^2 / J) = |S_total|^2
%     Coerente:   |sum_j S_total / J|^2 = |J * (S_total / J)|^2 = |S_total|^2
% =========================================================================
p_ref = 20e-6;

if isscalar(options.amplitude)
    Sk2 = (abs(options.amplitude)^2) * ones(1, Nf);
else
    Sk2 = abs(options.amplitude(:).').^2;
end

refSpec = 10 * log10( Sk2 / (p_ref^2) );

end
