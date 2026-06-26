% compare_actual_csms.m
% Loads the actual CSM files computed by the old and new code during validation
% and compares their values at 1000 Hz.

fselect = 1000;

% New CSM file path
new_csm_path = 'E:\Widmark\acbeam-test\ITA-CODE\10ms\CSM_51200Hz_Overlap_0.75_10ms.mat';
new_data = load(new_csm_path);

% Old CSM file path (let's find it in the USP-CODE directory)
old_dir = 'E:\Widmark\acbeam-test\USP-CODE\10ms';
files = dir(fullfile(old_dir, 'CSM_*.mat'));
if isempty(files)
    error('Could not find old CSM file in %s', old_dir);
end
old_csm_path = fullfile(old_dir, files(1).name);
fprintf('Found old CSM file: %s\n', old_csm_path);
old_data = load(old_csm_path);

% Find frequency index in new CSM
fs = 51200;
nfft = 16384;
freq_vector = (0 : nfft/2) * (fs / nfft);
[~, k_new] = min(abs(freq_vector - fselect));
fprintf('New CSM frequency: %.1f Hz (index %d)\n', freq_vector(k_new), k_new);

% Find frequency index in old CSM (old CSM is stored using frequency definition from FrequencyDefinition)
% Let's load the spectrum file to find the frequency vector of old code
spec_file = 'E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat';
spec_data = load(spec_file);
[~, k_old] = min(abs(spec_data.frequency - fselect));
fprintf('Old CSM frequency: %.1f Hz (index %d)\n', spec_data.frequency(k_old), k_old);

% Compare CSM matrices at this frequency
csm_new_k = new_data.CSM(:, :, k_new);
csm_old_k = old_data.CSM(:, :, k_old);

% Compute ratios
ratio_csm = csm_new_k ./ csm_old_k;
fprintf('\n--- CSM values at %d Hz (mic 1,1) ---\n', fselect);
fprintf('CSM_new: %e\n', csm_new_k(1,1));
fprintf('CSM_old: %e\n', csm_old_k(1,1));
fprintf('Ratio CSM_new / CSM_old: %f\n', csm_new_k(1,1) / csm_old_k(1,1));

DC = 10^(-0.6);
fprintf('Ratio (CSM_new * DC) / CSM_old: %f\n', (csm_new_k(1,1) * DC) / csm_old_k(1,1));
