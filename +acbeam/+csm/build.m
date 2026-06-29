function build(run_file, cfg)
% ACBEAM.CSM.BUILD  Computes and saves the Cross-Spectral Matrix (CSM).
%
% USAGE
%   acbeam.csm.build(run_file, cfg)
%
% DESCRIPTION
%   Loads raw microphone array data from a .mat file, computes the
%   one-sided Cross-Spectral Matrix (CSM) using Welch's method via
%   MATLAB's built-in cpsd(...,'mimo'), applies the configured frequency
%   range filter, and saves the result to a versioned .mat file (v7.3)
%   in a subdirectory named after the run.
%
%   The CSM is saved with shape [M x M x Nf], where:
%     M  = number of microphones
%     Nf = number of frequency bins within cfg.freq.fRange
%
%   GPU acceleration is supported via cfg.compute.use_gpu. If enabled,
%   data and window are transferred to GPU before cpsd; result is
%   gathered back to CPU before saving.
%
% INPUT
%   run_file   (1,1) string   full path to the raw data .mat file
%   cfg        (1,1) acbeam.config   configuration object
%
% OUTPUT
%   No direct output. Saves CSM to:
%     <run_file_dir>/<run_name>/CSM_<fs>Hz_Overlap_<ov>_<run_name>.mat
%
% PERFORMANCE NOTES
%   - cpsd(...,'mimo') is already BLAS-optimized internally; it computes
%     all M^2 cross-spectra in a single vectorized call.
%   - For large arrays (M > 64) or long signals, GPU acceleration via
%     cfg.compute.use_gpu = true can significantly reduce compute time.
%   - On CPU, ensure MATLAB is linked to a multithreaded BLAS (default
%     in most installations). Check with: maxNumCompThreads()
%   - The single largest lever on CPU time is nfft × number of blocks:
%     reducing BlockOverlap (e.g. 0.5 instead of 0.75) halves the number
%     of blocks and roughly halves compute time with minimal impact on
%     spectral averaging quality for long signals.
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.freq.nfft        = 16384;
%   cfg.freq.BlockOverlap = 0.75;
%   cfg.freq.fRange      = [500 8000];
%   acbeam.csm.build('data/run01.mat', cfg);
%
% SEE ALSO
%   acbeam.csm.load, acbeam.csm.diag_remove, acbeam.csm.coherence_weighting
%
% REFERENCES
%   Original implementation: CSMFast_r2021.m — USP Sao Carlos
%   Welch, P.D. (1967). The use of FFT for estimation of power spectra.
%   IEEE Trans. Audio Electroacoust., 15(2), 70-73.

    arguments (Input)
        run_file (1,1) string  {mustBeFile}
        cfg      (1,1) acbeam.config
    end

    % ------------------------------------------------------------------
    % Resolve output directory and file name
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    dirpath  = fullfile(filepath, name);
    [~, ~, ~] = mkdir(dirpath);                % creates dir silently if exists

    % ------------------------------------------------------------------
    % FFT parameters
    % ------------------------------------------------------------------
    fs       = cfg.freq.SampleRate;
    nfft     = cfg.freq.nfft;
    noverlap = round(cfg.freq.BlockOverlap * nfft);  % overlap in samples
    win      = window(str2func(cfg.freq.window), nfft);

    fmin = cfg.freq.fRange(1);
    fmax = cfg.freq.fRange(2);
    if isinf(fmax), fmax = fs / 2; end

    % ------------------------------------------------------------------
    % Load raw microphone data → pp [Nsamples x M]
    % ------------------------------------------------------------------
    data  = load(run_file);
    names = fieldnames(data);
    M     = numel(names);                      % number of microphones

    % pre-allocate and fill — avoids repeated cell2mat overhead
    Nsamples = numel(data.(names{1}).y_values.values);
    if cfg.freq.DataFraction < 1.0
        Nsamples = round(Nsamples * cfg.freq.DataFraction);
    end
    pp = zeros(Nsamples, M);
    for i = 1:M
        raw_val = data.(names{i}).y_values.values;
        pp(:, i) = detrend(raw_val(1:Nsamples), 'constant');     % Remove DC
    end

    % ------------------------------------------------------------------
    % GPU transfer (if enabled)
    % ------------------------------------------------------------------
    if cfg.compute.use_gpu
        try
            gpuDevice(cfg.compute.gpu_device);
            pp  = gpuArray(pp);
            win = gpuArray(win);
            fprintf('[acbeam.csm.build] Running on GPU (device %d).\n', cfg.compute.gpu_device);
        catch ME
            if cfg.compute.fallback_cpu
                warning('[acbeam.csm.build] GPU unavailable (%s). Falling back to CPU.', ME.message);
            else
                rethrow(ME);
            end
        end
    end

    % ------------------------------------------------------------------
    % Compute CSM via Welch's method
    % cpsd(...,'mimo') computes all M^2 cross-spectra in one vectorized
    % call — this is the most efficient approach on both CPU and GPU.
    % Output shape: [Nf_full x M x M]
    % ------------------------------------------------------------------
    fprintf('[acbeam.csm.build] Computing CSM (%d mics, nfft=%d, overlap=%.0f%%, Blocks=%d)...\n', ...
            M, nfft, cfg.freq.BlockOverlap * 100,cfg.numberOfBlocks(Nsamples));
    t0 = tic;
    % freq_vec = acbeam.utils.to_device(cfg.freqVector,cfg);
    [CSM, freq] = cpsd(pp, pp, win, noverlap, nfft, fs,"onesided", 'mimo');

    % ------------------------------------------------------------------
    % Frequency range filter — applied before saving (reduces file size)
    % ------------------------------------------------------------------
    pos = (freq >= fmin) & (freq <= fmax);
    CSM = CSM(pos, :, :);                      % [Nf x M x M]
    CSM = permute(CSM, [2 3 1]);               % → [M x M x Nf]
    % CSM = CSM./(16);
    % ------------------------------------------------------------------
    % Gather from GPU and save
    % ------------------------------------------------------------------
    CSM = gather(CSM);                         % no-op on CPU

    elapsed = toc(t0);
    fprintf('[acbeam.csm.build] Done in %.1f s. Nf=%d bins, M=%d mics.\n', ...
            elapsed, sum(pos), M);

    % ------------------------------------------------------------------
    % Save to v7.3 (HDF5) — enables partial loading by frequency slice
    % via matfile() in acbeam.csm.load
    % ------------------------------------------------------------------
    nameCSM  = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', fs, cfg.freq.BlockOverlap, name);
    save_path = fullfile(dirpath, nameCSM);
    save(save_path, 'CSM', '-v7.3');

    fprintf('[acbeam.csm.build] CSM saved to: %s\n', save_path);
end