function T = reproduce_liu2008_tables()
% REPRODUCE_LIU2008_TABLES  DBF validation against Liu et al. (2008).
%
% Reproduces the simulated differences between dipole (D-Beam) and monopole
% (M-Beam) peak levels of Liu, Quayle, Dowling & Sijtsma (2008):
%   Table II: one compact dipole (l = 2 mm), M = 0.1, HF 8000 Hz, LF 2000 Hz
%   Table V : 11 incoherent dipoles along a 10 cm wire (Table IV centres),
%             HF at 6300 Hz and U = 40 m/s, LF at 3150 Hz and U = 20 m/s
%
% The microphone fields are computed from Liu et al. Eqs. (13)-(17),
% independently of acbeam. Liu et al. use a flow towards +x, and acbeam
% uses Mach > 0 for a flow towards -x of the array coordinates, so the x
% coordinates of the arrays and sources are mirrored and Mach > 0 is used.
%
% The 48-microphone HF and LF arrays are representative logarithmic
% spirals with the apertures of the Markham wind-tunnel arrays (after
% Shin et al. 2007), not the exact layouts.
%
% Three D-Beam steering vectors are compared:
%   acbeam      current acbeam.steering.dipole (Sijtsma normalization of
%               the full dipole vector, dimensionless directivity)
%   pre-1.0     DPL = -j*omega*n.grad(te) applied to the normalized
%               monopole vector (acbeam before the fix)
%   Amaral form dimensionless directivity with the monopole normalization
%               sum_m |g_m| (Amaral et al. 2019)

here = fileparts(mfilename('fullpath'));
arr.HF = readmatrix(fullfile(here, 'array_markham_hf_48mics.txt'));
arr.LF = readmatrix(fullfile(here, 'array_markham_lf_48mics.txt'));
arr.HF(:, 1) = -arr.HF(:, 1);
arr.LF(:, 1) = -arr.LF(:, 1);
mir = [-1 1 1];
c = 343;
l = 0.002;

ref = struct('II_HF_Y', 21.56, 'II_HF_Z', 0.20, 'II_LF_Y', 14.39, 'II_LF_Z', 2.19, ...
             'V_HF_Z', 0.24, 'V_HF_Y', 4.57, 'V_LF_Z', 2.16, 'V_LF_Y', 7.22);
rows = {};

% Table II
caseII = {'Y', [0 0.005 0.6], [0 1 0]; 'Z', [0 0 0.6], [0 0 1]};
for a = ["HF" "LF"]
    f = 8000 * (a == "HF") + 2000 * (a == "LF");
    for k = 1:2
        xi = caseII{k, 2} .* mir; n = caseII{k, 3};
        P = {liuField(arr.(a), xi, n * l, [-0.1 0 0], c, f)};
        r = beamformAll(arr.(a), P, xi, n, 0.1, c, f);
        rows(end+1, :) = [{"II", a, caseII{k, 1}, f, ref.("II_" + a + "_" + caseII{k, 1})}, r]; %#ok<AGROW>
    end
end

% Table V
span = linspace(-0.05, 0.05, 11)';
caseV = {'Z', [0.075 0.003 0.60], [0 0 1], [0 1 0];
         'Y', [-0.005 0.465 0.60], [0 1 0], [0 0 1]};
for a = ["HF" "LF"]
    U = 40 * (a == "HF") + 20 * (a == "LF");
    f = 6300 * (a == "HF") + 3150 * (a == "LF");
    Ma = U / c;
    for k = 1:2
        ctr = caseV{k, 2} .* mir; n = caseV{k, 3}; wdir = caseV{k, 4};
        P = arrayfun(@(s) liuField(arr.(a), ctr + s * wdir, n * l, [-Ma 0 0], c, f), ...
            span, 'UniformOutput', false);
        r = beamformAll(arr.(a), P, ctr, n, Ma, c, f);
        rows(end+1, :) = [{"V", a, caseV{k, 1}, f, ref.("V_" + a + "_" + caseV{k, 1})}, r]; %#ok<AGROW>
    end
end

T = cell2table(rows, 'VariableNames', {'table', 'array', 'dipole', 'f_Hz', 'dS_Liu', ...
    'S_M', 'S_D', 'dS_acbeam', 'dS_pre10', 'dS_Amaral', 'peakOffset_mm'});
disp(T);
end

% -------------------------------------------------------------------------
function out = beamformAll(mics, P, ctr, n, Ma, c, f)
C = zeros(size(mics, 1));
for s = 1:numel(P), C = C + P{s} * P{s}'; end

cfg = acbeam.config.default();
cfg.physics.c = c;
cfg.physics.Mach = Ma;
cfg.mesh.z = ctr(3);
cfg.compute.use_gpu = false;
cfg.proc.DiagonalRemove = false;   % Liu et al. (2008): full CSM
[X, Y] = meshgrid(ctr(1) + (-0.25:0.0025:0.25), ctr(2) + (-0.25:0.0025:0.25));
mesh.X = X; mesh.Y = Y; mesh.gridSize = size(X);

hM = acbeam.steering.monopole(mics, mesh, cfg, frequency=f, verbose=false);
hD = acbeam.steering.dipole(mics, mesh, cfg, frequency=f, dipole_axis=n, verbose=false);
gD = acbeam.steering.dipole(mics, mesh, cfg, frequency=f, dipole_axis=n, ...
    normalized=false, verbose=false);
gM = acbeam.steering.monopole(mics, mesh, cfg, frequency=f, normalized=false, verbose=false);
hOld = -(2 * pi * f / c) * gD ./ sum(abs(gM), 1);   % pre-1.0: DPL .* normalized monopole
hAm  = gD ./ sum(abs(gD), 1);                       % Amaral normalization of the dipole vector

map = @(h) real(sum(conj(h) .* (C * h), 1));
SM = 10 * log10(max(map(hM)));
[bD, iD] = max(map(hD));
SD = 10 * log10(bD);
out = {SM, SD, SD - SM, 10 * log10(max(map(hOld))) - SM, 10 * log10(max(map(hAm))) - SM, ...
       1e3 * hypot(X(iD) - ctr(1), Y(iD) - ctr(2))};
end

% -------------------------------------------------------------------------
function p = liuField(mics, xi, lvec, M, c, f)
% Far-field pressure of a compact dipole (a = 1), Liu et al. (2008) Eq. (17).
r   = mics - xi;
Mr  = r * M(:);
b2  = 1 - sum(M.^2);
ra  = sqrt(Mr.^2 + b2 * sum(r.^2, 2));
dte = (-Mr + ra) / (c * b2);
gte = (-M + (Mr .* M + b2 * r) ./ ra) / (c * b2);
w   = 2 * pi * f;
p   = exp(-1i * w * dte) ./ (4 * pi * ra) .* (1i * w * (gte * lvec(:)));
end
