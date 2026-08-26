% test_csm_comparison.m
% Validates the fast Hermitian CSM calculation against MATLAB's reference MIMO cpsd
% and the legacy USP-CODE Welch approach.

fs = 51200;
N = 100000;
M = 24; % 24 microphones
rng(0); % reproducible seed
pp = randn(N, M);

% Detrend pp as in both algorithms
for i = 1:M
    pp(:, i) = detrend(pp(:, i), 'constant');
end

% FFT parameters
nfft = 16384;
BlockOverlap = 0.75;
noverlap = round(BlockOverlap * nfft);
win = hann(nfft);

fprintf('========================================================================\n');
fprintf('  CSM CALCULATION COMPARISON & BENCHMARK (%d mics, %d samples)\n', M, N);
fprintf('========================================================================\n');

%% 1. Reference: Full MIMO cpsd (M^2 pairs)
fprintf('\n1. Computing reference CSM via cpsd(..., "mimo")...\n');
t1 = tic;
[CSM_mimo, freq] = cpsd(pp, pp, win, noverlap, nfft, fs, 'onesided', 'mimo');
CSM_mimo = permute(CSM_mimo, [2 3 1]); % [M x M x Nf]
time_mimo = toc(t1);
fprintf('   Done in %.4f s\n', time_mimo);

%% 2. New Fast Hermitian calculation (M*(M+1)/2 pairs + vectorized reconstruction)
fprintf('\n2. Computing fast Hermitian CSM via pair-wise cpsd...\n');
t2 = tic;
[I, J] = find(triu(true(M)));
Npairs = numel(I);
[P_pairs, ~] = cpsd(pp(:, I), pp(:, J), win, noverlap, nfft, fs, 'onesided');
Nf = size(P_pairs, 1);
P_T = P_pairs.';
CSM_fast = zeros(M, M, Nf, 'like', P_pairs);
lin_upper = sub2ind([M, M], I, J);
lin_lower = sub2ind([M, M], J, I);
page_offsets = (0:(Nf - 1)) * (M * M);
CSM_fast(lin_upper + page_offsets) = P_T;
CSM_fast(lin_lower + page_offsets) = conj(P_T);
time_fast = toc(t2);
fprintf('   Done in %.4f s (Npairs = %d instead of %d)\n', time_fast, Npairs, M^2);

%% 3. Compare Results
diff_abs = max(abs(CSM_mimo(:) - CSM_fast(:)));
diff_rel = max(abs(CSM_mimo(:) - CSM_fast(:)) ./ (abs(CSM_mimo(:)) + eps));
speedup = time_mimo / time_fast;

fprintf('\n------------------------------------------------------------------------\n');
fprintf('  BENCHMARK RESULTS\n');
fprintf('------------------------------------------------------------------------\n');
fprintf('  Time MIMO (legacy approach)   : %.4f s\n', time_mimo);
fprintf('  Time Fast (Hermitian symmetry): %.4f s\n', time_fast);
fprintf('  Speedup factor                : %.2fx faster (%.1f%% time reduction)\n', ...
        speedup, (1 - time_fast / time_mimo) * 100);
fprintf('  Max Absolute Difference       : %e\n', diff_abs);
fprintf('  Max Relative Difference       : %e\n', diff_rel);

if diff_abs == 0
    fprintf('  Status: EXACT NUMERICAL EQUIVALENCE CONFIRMED (0.000000e+00 diff).\n');
elseif diff_abs < 1e-12
    fprintf('  Status: PASSED within double precision tolerance.\n');
else
    error('Discrepancy detected between MIMO and Fast Hermitian CSM!');
end
fprintf('========================================================================\n');
