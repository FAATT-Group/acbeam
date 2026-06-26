% compare_spectra.m
% Loads new and old spectrum files, displays comparisons.

% Path to new spectrum
new_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms\CBF\Spectrum_CBF_51200Hz_Overlap_0.50_Lxy_1.000_1.100m_dxy_0.040_0.040m_Cxy_0.000_0.000_z_0.645m_10ms.mat';
new_data = load(new_file);

% Path to old spectrum (from validation.m)
old_file = 'E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat';
old_data = load(old_file);

% Let's align frequencies. Since fResolution = 3.125 Hz:
% Let's find some overlapping frequencies, e.g. 1000 Hz, 2000 Hz, 5000 Hz
freqs_to_check = [1000, 2000, 5000, 8000];

fprintf('--- Spectrum Comparison (Normalized by PSF) ---\n');
for f = freqs_to_check
    [~, idx_new] = min(abs(new_data.frequency - f));
    [~, idx_old] = min(abs(old_data.frequency - f));
    
    val_new = new_data.spectrum(idx_new);
    val_old = old_data.Spectrum(idx_old);
    diff_val = val_new - val_old;
    
    fprintf('Freq: %7.1f Hz | New: %6.2f dB | Old: %6.2f dB | Diff: %6.2f dB\n', ...
            new_data.frequency(idx_new), val_new, val_old, diff_val);
end

fprintf('\n--- Spectrum Comparison (No PSF Normalization) ---\n');
% Wait! Does new_data contain a noPSF spectrum?
% In validation.m:
% [spec_noPSF, freq] = acbeam.results.spectrum(run_file, cfg, todB=true);
% when cfg.proc.PSFNorm = false.
% Let's compute it here on the fly if needed, or check if we can load it from another run.
% For now, let's load old Spectrum_noPSF and compare:
% Let's check if the old data has Spectrum_noPSF
if isfield(old_data, 'Spectrum_noPSF')
    fprintf('Old file contains Spectrum_noPSF.\n');
else
    fprintf('Old file does NOT contain Spectrum_noPSF.\n');
end

% Let's also check the raw values (non-dB) by converting back:
% dB = 10 * log10(val / 4e-10) => val = 4e-10 * 10^(dB/10)
fprintf('\n--- Power Spectral Density Ratios (New / Old) ---\n');
for f = freqs_to_check
    [~, idx_new] = min(abs(new_data.frequency - f));
    [~, idx_old] = min(abs(old_data.frequency - f));
    
    val_new_linear = 4e-10 * 10^(new_data.spectrum(idx_new) / 10);
    val_old_linear = 4e-10 * 10^(old_data.Spectrum(idx_old) / 10);
    ratio = val_new_linear / val_old_linear;
    
    fprintf('Freq: %7.1f Hz | Ratio (New/Old): %f (approx %f)\n', ...
            new_data.frequency(idx_new), ratio, log2(ratio));
end
