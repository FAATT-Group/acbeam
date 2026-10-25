function build(target_path, arg2, arg3)
% ACBEAM.CSM.BUILD  Computes and saves the Cross-Spectral Matrix (CSM).
%
% USAGE
%   acbeam.csm.build(target_path, data, cfg)   % Direct time-series input
%   acbeam.csm.build(run_file, cfg)            % Auto-reads SCADAS/Siemens file
%
% DESCRIPTION
%   Computes the one-sided Cross-Spectral Matrix (CSM) using Welch's method via
%   vectorized multidimensional FFT and batched tensor outer product (GEMM).
%   To maximize computational efficiency and ensure numerical stability, the
%   function exploits the Hermitian symmetry of the CSM (G_ij(f) = conj(G_ji(f)))
%   by projecting the upper-triangular terms onto the lower triangle and
%   guaranteeing a strictly real diagonal.
%
%   Data input is decoupled from the file format:
%     1. Generalized mode: Pass any raw time-series matrix 'data' [Nsamples x M]
%        from any data acquisition system (NI PXI, B&K, custom DAQ, synthetic).
%     2. SCADAS mode (legacy convenience): Pass the path to a SCADAS/Siemens
%        .mat file and the config object; the data is read automatically via
%        acbeam.utils.read_scadas.
%
%   The resulting CSM is saved to a versioned HDF5 .mat file (v7.3) in a
%   subdirectory named after the target run, enabling efficient partial
%   loading by frequency slice via acbeam.csm.load.
%
% INPUT
%   target_path (1,1) string        Path/name for the run (used to create output folder & filename)
%   data        (:,:) double        Microphone time-series matrix [Nsamples x M] (if 3 arguments)
%   cfg         (1,1) acbeam.config Configuration object
%
% OUTPUT
%   No direct return value. Saves CSM to:
%     <target_dir>/<target_name>/CSM_<fs>Hz_Overlap_<ov>_<target_name>.mat
%     Variable saved: CSM [M x M x Nf]
%
% PERFORMANCE NOTES
%   - Multidimensional FFT (cuFFT/FFTW): Computes FFT across all M channels
%     simultaneously in a single batched operation, avoiding pairwise memory explosion.
%   - Batched Tensor GEMM: Evaluates cross-spectral matrices across all frequency bins
%     via pagemtimes (NVIDIA cuBLAS on GPU, AVX/BLAS on CPU), achieving >30x speedup.
%   - Hermitian enforcement: Strict upper-triangular projection ensures exact
%     Hermitian symmetry and a real diagonal without redundant pairwise evaluation.
%   - GPU acceleration: Enabled via cfg.compute.use_gpu.
%   - Memory-bounded block batching: Welch blocks are processed in batches
%     whose size is derived from the available device memory, and the CSM
%     is accumulated across batches (mathematically identical to processing
%     all blocks at once). Peak memory no longer scales with record length,
%     so long records fit on small GPUs (e.g. 4-8 GB) without relying on
%     driver-level system-memory fallback (Windows only).
%   - Out-of-memory recovery: if a GPU allocation fails during computation
%     and cfg.compute.fallback_cpu is true, the CSM is recomputed on the CPU.
%
% EXAMPLE
%   % 1. Direct matrix input (generic DAQ):
%   cfg = acbeam.config();
%   cfg.freq.nfft = 16384;
%   raw_data = randn(50000, 24); % 24 channels
%   acbeam.csm.build('runs/experiment_01.mat', raw_data, cfg);
%
%   % 2. Read SCADAS file and build:
%   [raw_data, fs] = acbeam.utils.read_scadas('data/run01.mat');
%   cfg.freq.SampleRate = fs;
%   acbeam.csm.build('data/run01.mat', raw_data, cfg);
%
%   % 3. Legacy one-step SCADAS build:
%   acbeam.csm.build('data/run01.mat', cfg);
%
% SEE ALSO
%   acbeam.csm.load, acbeam.csm.diagRemove, acbeam.csm.coherenceWeighting,
%   acbeam.utils.read_scadas

    % ------------------------------------------------------------------
    % Argument parsing and dispatch
    % ------------------------------------------------------------------
    if nargin == 2
        % Signature: build(run_file, cfg)
        target_path = string(target_path);
        cfg = arg2;
        if ~isa(cfg, 'acbeam.config')
            error('acbeam:csm:build:invalidConfig', ...
                'Second argument must be an instance of acbeam.config.');
        end
        if ~isfile(target_path)
            error('acbeam:csm:build:fileNotFound', ...
                'Run file not found: %s', target_path);
        end
        % Ingest data using SCADAS reader
        [data, file_fs] = acbeam.utils.read_scadas(target_path);
        if ~isnan(file_fs) && file_fs > 0
            if abs(file_fs - round(file_fs)) < 1e-3
                cfg.freq.SampleRate = round(file_fs);
            else
                cfg.freq.SampleRate = file_fs;
            end
        end
    elseif nargin == 3
        % Signature: build(target_path, data, cfg)
        target_path = string(target_path);
        data = arg2;
        cfg  = arg3;
        if ~isnumeric(data) || ~ismatrix(data) || isempty(data)
            error('acbeam:csm:build:invalidData', ...
                'Data must be a non-empty 2D numeric matrix [Nsamples x M].');
        end
        if ~isa(cfg, 'acbeam.config')
            error('acbeam:csm:build:invalidConfig', ...
                'Third argument must be an instance of acbeam.config.');
        end
    else
        error('acbeam:csm:build:invalidArgs', ...
            'Invalid syntax. Use acbeam.csm.build(target_path, data, cfg) or acbeam.csm.build(run_file, cfg).');
    end

    % ------------------------------------------------------------------
    % Resolve output directory and file name
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(target_path);
    if filepath == ""
        dirpath = fullfile(pwd, name);
    else
        dirpath = fullfile(filepath, name);
    end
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
    % Prepare microphone signals
    % ------------------------------------------------------------------
    [Nsamples_total, M] = size(data);
    Nsamples = Nsamples_total;
    if cfg.freq.DataFraction < 1.0
        Nsamples = round(Nsamples_total * cfg.freq.DataFraction);
        data = data(1:Nsamples, :);
    end

    % Remove DC offset (constant detrend across channels)
    pp = detrend(double(data), 'constant');
    clear data;

    % One-sided frequency grid: DC to Nyquist
    Nbins_full = nfft / 2 + 1;
    freq = (0:Nbins_full-1)' * (fs / nfft);

    % Frequency range filter applied before matrix multiplication
    pos = (freq >= fmin) & (freq <= fmax);
    Nf_filt = sum(pos);
    freq_filt = freq(pos);

    % ------------------------------------------------------------------
    % Welch block segmentation setup
    % ------------------------------------------------------------------
    step = nfft - noverlap;
    nBlocks = floor((Nsamples - noverlap) / step);
    if nBlocks < 1
        error('acbeam:csm:build:insufficientSamples', ...
            'Signal length (%d samples) is shorter than nfft (%d).', Nsamples, nfft);
    end

    [I_up, J_up] = find(triu(true(M)));
    Npairs = numel(I_up);

    fprintf('[acbeam.csm.build] Computing CSM (%d mics, %d pairs, nfft=%d, overlap=%.0f%%, Blocks=%d, Nf=%d)...\n', ...
            M, Npairs, nfft, cfg.freq.BlockOverlap * 100, nBlocks, Nf_filt);
    t0 = tic;

    idx = (1:nfft)' + (0:nBlocks-1)*step;

    % ------------------------------------------------------------------
    % GPU Device Verification & Robust Batch Execution with Fallback
    % ------------------------------------------------------------------
    use_gpu = cfg.compute.use_gpu;
    if use_gpu
        try
            gpuDevice(cfg.compute.gpu_device);
            fprintf('[acbeam.csm.build] Running on GPU (device %d).\n', cfg.compute.gpu_device);
        catch ME
            if cfg.compute.fallback_cpu
                warning('[acbeam.csm.build] GPU unavailable (%s). Falling back to CPU.', ME.message);
                use_gpu = false;
            else
                rethrow(ME);
            end
        end
    end

    csm_computed = false;
    while ~csm_computed
        try
            if use_gpu
                % Calculate adaptive block batch size based on available GPU memory
                g = gpuDevice(cfg.compute.gpu_device);
                avail_mem = g.AvailableMemory;
                % Memory estimate per block:
                % X_batch (8B), F_batch (16B), F_filt (16B), Z_batch (16B) + cuFFT/GEMM workspace
                bytes_per_block = (nfft * M * 16 * 4) + (Nf_filt * M * 16 * 2);
                safe_mem = max(avail_mem * 0.35, 256e6);
                batch_size = max(1, min(nBlocks, floor(safe_mem / bytes_per_block)));
                batch_size = min(batch_size, 100);

                win_dev = gpuArray(win);
                CSM = zeros(M, M, Nf_filt, 'like', complex(gpuArray(1.0)));
            else
                batch_size = min(nBlocks, 64);
                win_dev = win;
                CSM = zeros(M, M, Nf_filt, 'like', complex(1.0));
            end

            nBatches = ceil(nBlocks / batch_size);
            if nBatches > 1
                fprintf('[acbeam.csm.build] Memory-bounded processing: %d blocks in %d batch(es) of <= %d blocks.\n', ...
                        nBlocks, nBatches, batch_size);
            end

            % Accumulate outer products across block batches
            for b_idx = 1:batch_size:nBlocks
                b_range = b_idx : min(b_idx + batch_size - 1, nBlocks);
                sub_blocks = numel(b_range);
                b_cols = reshape(idx(:, b_range), [], 1);

                if use_gpu
                    raw_slice = gpuArray(pp(b_cols, :));
                else
                    raw_slice = pp(b_cols, :);
                end
                X_batch = reshape(raw_slice, [nfft, sub_blocks, M]) .* win_dev;
                clear raw_slice;

                % Multidimensional FFT along dimension 1
                F = fft(X_batch, nfft, 1);
                clear X_batch;

                % Spectral filtering & page permutation for GEMM
                F = F(pos, :, :);
                Z = permute(F, [3 2 1]);
                clear F;

                % Batched Tensor Outer Product (cuBLAS GEMM on GPU, AVX/BLAS on CPU)
                CSM = CSM + pagemtimes(Z, 'none', Z, 'ctranspose');
                clear Z;
            end

            csm_computed = true;
        catch ME
            if use_gpu && cfg.compute.fallback_cpu
                warning('[acbeam.csm.build] GPU execution failed (%s: %s). Falling back to CPU.', ...
                    ME.identifier, ME.message);
                use_gpu = false;
                clear CSM win_dev X_batch F Z raw_slice;
            else
                rethrow(ME);
            end
        end
    end
    clear pp win_dev;

    % Welch scaling: 1 / (fs * sum(win^2) * nBlocks)
    scale = 1.0 / (fs * sum(win.^2) * nBlocks);
    CSM = CSM * scale;

    % One-sided spectral doubling for interior frequencies (0 < f < fs/2)
    interior = (freq_filt > 0) & (freq_filt < fs/2);
    CSM(:, :, interior) = CSM(:, :, interior) * 2.0;

    % ------------------------------------------------------------------
    % Strict Upper-Triangular Hermitian Enforcement
    % ------------------------------------------------------------------
    % Preserves exact Hermitian symmetry (S_ji = conj(S_ij)) by projecting
    % the upper-triangular elements onto the lower triangle and guaranteeing
    % a strictly real diagonal.
    is_off_diag  = (I_up ~= J_up);
    lin_dest     = sub2ind([M, M], J_up(is_off_diag), I_up(is_off_diag));
    lin_src      = sub2ind([M, M], I_up(is_off_diag), J_up(is_off_diag));
    page_offsets = (0:(Nf_filt - 1)) * (M * M);

    all_dest = lin_dest + page_offsets;
    all_src  = lin_src  + page_offsets;
    CSM(all_dest) = conj(CSM(all_src));

    lin_diag = sub2ind([M, M], 1:M, 1:M);
    all_diag = lin_diag' + page_offsets;
    CSM(all_diag) = real(CSM(all_diag));

    % ------------------------------------------------------------------
    % Gather from GPU if needed
    % ------------------------------------------------------------------
    if use_gpu
        CSM = gather(CSM);
    end

    elapsed = toc(t0);
    fprintf('[acbeam.csm.build] Done in %.2f s. Nf=%d bins, M=%d mics.\n', ...
            elapsed, Nf_filt, M);

    % ------------------------------------------------------------------
    % Save to v7.3 (HDF5) — enables partial loading by frequency slice
    % ------------------------------------------------------------------
    nameCSM   = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', round(fs), cfg.freq.BlockOverlap, name);
    save_path = fullfile(dirpath, nameCSM);
    save(save_path, 'CSM', '-v7.3');

    fprintf('[acbeam.csm.build] CSM saved to: %s\n', save_path);
end