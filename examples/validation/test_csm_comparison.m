% test_csm_comparison.m
% Generates synthetic data, computes CSM using old and new methods,
% and prints the ratios to debug the scaling issue.

fs = 51200;
N = 50000;
M = 2; % 2 microphones
rng(0); % seed
pp = randn(N, M);

% Detrend pp as in both algorithms
for i = 1:M
    pp(:, i) = detrend(pp(:, i), 'constant');
end

% FFT parameters
nfft = 16384;
BlockOverlap = 0.50;
noverlap = round(BlockOverlap * nfft);
win = hanning(nfft);

% Old CSM manual calculation (simplified from CSMFast_r2021.m)
% fParameters = [0, 10000, fs/nfft]
fRes = fs / nfft;
fParameters = [0, 10000, fRes];

BlockSamples = round(fs / fParameters(1,3)); % which is nfft
CorrectionFFT = 2 * (((BlockSamples/2)-1)/(BlockSamples/2));
BackShift = round(BlockSamples./(1/BlockOverlap), 0);
NumberOfDataBlocks = floor(((2*(N/1))/BlockSamples) - 1);
DataTaper = hanning(BlockSamples);
CorrectionEnergyWindowing = BlockSamples / sum(DataTaper.^2);
CorrectionInfiniteBaffle = 10^(-0.6); % -6dB

% Note: in CSMFast, CorrectionTotal is applied
CorrectionTotal = CorrectionEnergyWindowing * CorrectionInfiniteBaffle * CorrectionFFT;
DataTaper_mat = repmat(DataTaper, 1, M);

S = zeros(BlockSamples/2, M^2);
for a = 1:NumberOfDataBlocks
    DataBlock = pp((a-1)*(BlockSamples - BackShift)+1 : BlockSamples+(a-1)*(BlockSamples-BackShift), :);
    DataBlock = DataBlock - repmat(mean(DataBlock), BlockSamples, 1);
    DataBlock = DataBlock .* DataTaper_mat;
    DataBlock = fft(DataBlock) / BlockSamples;
    DataBlock = DataBlock(1:BlockSamples/2, :);
    
    P = zeros(BlockSamples/2, M^2);
    d = 1;
    for b_idx = 1:size(DataBlock, 2)
        for c_idx = b_idx:size(DataBlock, 2)
            P(:, d) = DataBlock(:, c_idx) .* conj(DataBlock(:, b_idx));
            d = d + 1;
        end
    end
    
    S = S + P * CorrectionTotal / (fs / BlockSamples);
end

S = S ./ double(NumberOfDataBlocks);
Sf = zeros(M, M, size(S, 1));
c = 1;
for a = 1:M
    for b_idx = a:M
        Sf(a, b_idx, :) = S(:, c);
        c = c + 1;
    end
end

% phase correction
CSM_old = zeros(M, M, size(S, 1));
for i = 1:size(S, 1)
    CSM_old(:, :, i) = Sf(:, :, i) + Sf(:, :, i)' - eye(M).*Sf(:, :, i);
end


% New CSM calculation using cpsd (from acbeam.csm.build)
[CSM_new, freq] = cpsd(pp, pp, win, noverlap, nfft, fs, 'onesided', 'mimo');

% Align frequency ranges
% Let's look at one frequency bin, e.g., index 100
bin = 100;
val_old = CSM_old(:, :, bin);
val_new = CSM_new(bin, :, :);
val_new_sq = squeeze(val_new);

fprintf('Frequency bin: %d, Freq: %.1f Hz\n', bin, freq(bin));
fprintf('CSM_old (mic 1,1): %e\n', val_old(1,1));
fprintf('CSM_new (mic 1,1): %e\n', val_new_sq(1,1));
fprintf('Ratio CSM_new / CSM_old: %f\n', val_new_sq(1,1) / val_old(1,1));
fprintf('Ratio CSM_old / CSM_new: %f\n', val_old(1,1) / val_new_sq(1,1));

% Let's see what happens without CorrectionInfiniteBaffle in old
val_old_no_baffle = val_old / CorrectionInfiniteBaffle;
fprintf('Ratio CSM_new / CSM_old_no_baffle: %f\n', val_new_sq(1,1) / val_old_no_baffle(1,1));
fprintf('Ratio CSM_old_no_baffle / CSM_new: %f\n', val_old_no_baffle(1,1) / val_new_sq(1,1));
