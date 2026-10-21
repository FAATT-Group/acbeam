function cbf(run_file, arg2, arg3, arg4, varargin)
% ACBEAM.ALGORITHMS.CBF  Conventional Beamforming (CBF) algorithm.
%
% USAGE
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, data=raw_data)
%   acbeam.algorithms.cbf(run_file, data, array, mesh, cfg)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, saveBatch=128)
%
% DESCRIPTION
%   Computes the acoustic source map b(n,f) for each scan plane grid point
%   and frequency using the frequency-domain conventional beamforming
%   formulation (Eq. 3, Amaral et al. 2019):
%
%     b(n,f) = h(n,f)^H * CSM(f) * h(n,f)
%
%   where h is the normalized steering vector from acbeam.steering.monopole.
%   The result is normalized by the PSF value at the reference point so
%   that the map is in physical units [Pa^2/Hz].
%
%   Data / CSM handling:
%     - If cfg.proc.CSMCalculus == 1:
%         * If 'data' [Nsamples x M] is provided (positional or via data=...),
%           it calculates the CSM via acbeam.csm.build(run_file, data, cfg).
%         * If 'data' is omitted, it auto-reads the SCADAS file at run_file
%           via acbeam.csm.build(run_file, cfg).
%     - If cfg.proc.CSMCalculus == 0:
%         * Loads the pre-existing CSM from disk via acbeam.csm.load.
%
%   Processing options (all controlled via cfg):
%     - CSM computation or load from file  (cfg.proc.CSMCalculus)
%     - CSM diagonal removal               (cfg.proc.DiagonalRemove)
%     - Coherence weighting                (cfg.proc.CW)
%     - PSF normalization                  (cfg.proc.PSFNorm)
%     - GPU acceleration                   (cfg.compute.use_gpu)
%
%   Results are written to a versioned v7.3 matfile [Ny x Nx x Nf] using
%   partial writes every saveBatch frequencies, so progress is preserved
%   if the run is interrupted.
%
% INPUT
%   run_file  (1,1) string        path/identifier used to resolve CSM and output folders
%   array     (:,3) double        microphone positions [x y z]            [m]
%   mesh      struct              scan plane grid (acbeam.mesh.build)
%   cfg       (1,1) acbeam.config configuration object
%
% OPTIONAL INPUT (positional or name-value)
%   data      (:,:) double        raw microphone time-series matrix [Nsamples x M]
%                                 (used only if cfg.proc.CSMCalculus == 1)
%
% OPTIONS (name-value)
%   data       (:,:) double   microphone time-series matrix [Nsamples x M]
%   saveBatch  (1,1) double   number of frequencies to accumulate before
%                             writing to disk (default: 64)
%   startFrom  (1,1) string   controls how the processing starts
%                             "firstFreq"  = starts from the first frequency (default)
%                             "latestFreq" = resumes from the latest saved frequency
% OUTPUT
%   No direct return value. Saves to matfile (default 'compact' naming style):
%     <run_dir>/<run_name>/CBF/CBF_<fs>k_ov<ov>_L<Lx>_<Ly>_d<dx>_<dy>_C<Cx>_<Cy>_z<z>.mat
%     Variables: b [Ny x Nx x Nf], fvec [1 x Nf], mesh, z, PSF, latestFreqIdx
%     (latestFreqIdx records checkpoint index for resumption via startFrom="latestFreq")
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.proc.CSMCalculus    = 1;
%   cfg.proc.DiagonalRemove = 1;
%   mesh = acbeam.mesh.build(cfg);
%
%   % 1. Pass raw time-series data matrix directly:
%   raw_data = randn(50000, 24);
%   acbeam.algorithms.cbf('runs/run01.mat', array, mesh, cfg, data=raw_data);
%
%   % 2. Auto-load SCADAS file:
%   acbeam.algorithms.cbf('data/run01.mat', array, mesh, cfg);
%
% SEE ALSO
%   acbeam.csm.build, acbeam.csm.load, acbeam.steering.monopole,
%   acbeam.array.psf, acbeam.csm.diagRemove, acbeam.csm.coherenceWeighting
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.

    % ------------------------------------------------------------------
    % Argument parsing and dispatch
    % ------------------------------------------------------------------
    if nargin < 4
        error('acbeam:algorithms:cbf:minArgs', ...
            'Not enough input arguments. Minimum 4 arguments required: cbf(run_file, array, mesh, cfg).');
    end

    run_file = string(run_file);
    data = [];

    if isa(arg4, 'acbeam.config')
        % Signature: cbf(run_file, array, mesh, cfg, [Name=Value])
        array   = arg2;
        mesh    = arg3;
        cfg     = arg4;
        nv_args = varargin;
    elseif nargin >= 5 && isa(varargin{1}, 'acbeam.config')
        % Signature: cbf(run_file, data, array, mesh, cfg, [Name=Value])
        data    = arg2;
        array   = arg3;
        mesh    = arg4;
        cfg     = varargin{1};
        nv_args = varargin(2:end);
    else
        error('acbeam:algorithms:cbf:invalidArgs', ...
            'Invalid arguments. Expected cbf(run_file, array, mesh, cfg, ...) or cbf(run_file, data, array, mesh, cfg, ...).');
    end

    % Parse optional name-value arguments
    options = struct();
    options.saveBatch = 64;
    options.startFrom = "firstFreq";
    options.data      = data;

    if ~isempty(nv_args)
        p = inputParser;
        p.FunctionName = 'acbeam.algorithms.cbf';
        addParameter(p, 'data', data, @(x) isnumeric(x) && ismatrix(x));
        addParameter(p, 'saveBatch', 64, @(x) isnumeric(x) && isscalar(x) && x > 0 && mod(x, 1) == 0);
        addParameter(p, 'startFrom', "firstFreq", @(x) ismember(string(x), ["firstFreq", "latestFreq"]));
        parse(p, nv_args{:});

        options.data      = p.Results.data;
        options.saveBatch = p.Results.saveBatch;
        options.startFrom = string(p.Results.startFrom);
    end

    % ------------------------------------------------------------------
    % Resolve output path
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    if filepath == ""
        dirpathCBF = fullfile(pwd, name, 'CBF');
    else
        dirpathCBF = fullfile(filepath, name, 'CBF');
    end
    [~, ~, ~] = mkdir(dirpathCBF);

    [nameCBF, save_path] = acbeam.utils.filename(cfg, name, 'CBF', dirpath=dirpathCBF);

    % Safeguard against corrupted or incomplete files from previous aborted runs
    if exist(save_path, "file")
        fileInfo = dir(save_path);
        if ~isempty(fileInfo) && fileInfo.bytes == 0
            warning('[acbeam.algorithms.cbf] Found empty (0-byte) file at: %s. Removing corrupt file.', save_path);
            try, delete(save_path); catch, end
            options.startFrom = 'firstFreq';
        elseif isequal(options.startFrom, 'firstFreq')
            % Starting fresh: remove any previous file to guarantee clean HDF5 allocation
            try, delete(save_path); catch, end
        elseif isequal(options.startFrom, 'latestFreq')
            try
                test_mf = matfile(save_path, 'Writable', true);
                idx_check = test_mf.latestFreqIdx;
                if idx_check <= 0
                    clear test_mf;
                    warning('[acbeam.algorithms.cbf] Incomplete file with latestFreqIdx <= 0: %s. Removing and recomputing.', save_path);
                    try, delete(save_path); catch, end
                    options.startFrom = 'firstFreq';
                elseif idx_check >= numel(cfg.freqVector)
                    clear test_mf;
                    fprintf('[acbeam.algorithms.cbf] All %d frequencies already computed. Skipping %s.\n', ...
                        numel(cfg.freqVector), nameCBF);
                    return;
                else
                    % Verify the dataset chunk up to latestFreqIdx is readable and intact
                    test_b = test_mf.b(1, 1, idx_check); %#ok<NASGU>
                    clear test_mf test_b;
                end
            catch ME
                clear test_mf;
                warning('[acbeam.algorithms.cbf] Incomplete or corrupt file detected (%s): %s. Removing and recomputing.', ME.message, save_path);
                try, delete(save_path); catch, end
                options.startFrom = 'firstFreq';
            end
        end
    end

    if ~exist(save_path, "file")
        options.startFrom = 'firstFreq';
    end

    % ------------------------------------------------------------------
    % Parameters
    % ------------------------------------------------------------------
    fvec  = cfg.freqVector;
    Nf    = numel(fvec);
    Ny    = mesh.gridSize(1);
    Nx    = mesh.gridSize(2);

    % ------------------------------------------------------------------
    % CSM — compute if requested, then load matfile object for partial reading
    % ------------------------------------------------------------------
    if cfg.proc.CSMCalculus
        if isempty(options.data)
            acbeam.csm.build(run_file, cfg);
        else
            acbeam.csm.build(run_file, options.data, cfg);
        end
    end
    CSM = acbeam.csm.load(run_file, cfg, 'k', -1);   % [M x M x Nf]

    % ------------------------------------------------------------------
    % PSF computation
    % ------------------------------------------------------------------
    if isequal(options.startFrom, 'firstFreq')
        PSF = acbeam.array.psf(array, mesh, cfg);   % [Ny x Nx x Nf]
    end

    % ------------------------------------------------------------------
    % GPU setup
    % ------------------------------------------------------------------
    use_gpu = cfg.compute.use_gpu;
    if use_gpu
        try
            g = gpuArray(ones(2)); %#ok<NASGU>
            fprintf('[acbeam.algorithms.cbf] Running on GPU (device %d).\n', cfg.compute.gpu_device);
            clear g
        catch ME
            if cfg.compute.fallback_cpu
                warning('[acbeam.algorithms.cbf] GPU unavailable: %s. Falling back to CPU.', ME.message);
                use_gpu = false;
                cfg.compute.use_gpu = false;
            else
                rethrow(ME);
            end
        end
    end

    % ------------------------------------------------------------------
    % Resolve conditional operations as function handles — evaluated
    % once before the loop so no branching inside the hot path
    % ------------------------------------------------------------------

    % diagonal removal
    if cfg.proc.DiagonalRemove
        apply_dr = @acbeam.csm.diagRemove;
    else
        apply_dr = @(x) x;
    end

    % coherence weighting — returns H_k weighted by [M x 1] vector
    if cfg.proc.CW
        apply_cw = @(CSM_k, H_k) H_k .* acbeam.csm.coherenceWeighting(CSM_k);
    else
        apply_cw = @(~, H_k) H_k;
    end

    % HardWall - Discount -6dB if the antenna is positioned on wall
    DC = 1;
    if cfg.proc.HardWall
        DC = 10^(-0.6);
    end

    % ------------------------------------------------------------------
    % Pre-allocate output matfile — enables partial writes per batch
    % ------------------------------------------------------------------
    mf = matfile(save_path, 'Writable', true);

    k0 = 1;
    switch options.startFrom
        case 'firstFreq'
            mf.b        = complex(zeros(Ny, Nx, Nf, 'single'));
            mf.fvec     = fvec;
            mf.mesh     = mesh;
            mf.z        = cfg.mesh.z;
            mf.PSF      = gather(PSF);
            clear PSF;
            mf.latestFreqIdx = 0;
        case 'latestFreq'
            saved_idx = mf.latestFreqIdx;
            % If an older run initialized latestFreqIdx=1 on firstFreq before writing:
            if saved_idx == 1 && options.saveBatch > 1 && Nf > 1
                saved_idx = 0;
            end
            k0 = saved_idx + 1;
            if k0 > Nf
                fprintf('[acbeam.algorithms.cbf] All %d frequencies already computed. Nothing to do.\n', Nf);
                return;
            end
        otherwise
            error('acbeam:algorithms:cbf:unknownStartFrom', ...
                'Unknown startFrom option: %s', options.startFrom);
    end

    % batch accumulator — flushed to disk every saveBatch frequencies
    batchFreq = options.saveBatch;

    % ------------------------------------------------------------------
    % Beamforming loop — no if-statements inside
    % ------------------------------------------------------------------
    if k0 > 1
        fprintf('[acbeam.algorithms.cbf] Resuming CBF loop from frequency %d/%d (batch=%d)...\n', k0, Nf, batchFreq);
    else
        fprintf('[acbeam.algorithms.cbf] Starting CBF loop (%d frequencies, batch=%d)...\n', Nf, batchFreq);
    end
    t0 = tic;

    if ~use_gpu
        % ------------------------------------------------------------------
        % CPU loop - Process vectorized by each frequency batch
        % ------------------------------------------------------------------
        for kb = k0:batchFreq:Nf
            k_end = min(kb + batchFreq - 1, Nf);

            % load and optionally process CSM slice
            CSM_k = CSM.CSM(:, :, kb:k_end);                               % [M x M x batchFreq]

            % steering vector for this frequency batch (evaluated before diagonal removal if CW enabled)
            H_k = acbeam.steering.monopole(array, mesh, cfg, frequency=fvec(kb:k_end), normalized=true, verbose=false);
            H_k = apply_cw(CSM_k, H_k);                                    % [M x Ngrid x batchFreq]

            % process CSM: diagonal removal and HardWall discount
            CSM_k = apply_dr(CSM_k) .* DC;                                 % Apply Diag Remove and Discount

            % CBF: b(n,k) = h_k^H * CSM_k * h_k
            CH  = pagemtimes(CSM_k, H_k);                                  % [M x Ngrid x batchFreq]
            b_k = sum(conj(H_k) .* CH, 1);                                 % [1 x Ngrid x batchFreq]

            b_k = reshape(b_k, Ny, Nx, []);

            % Flush batch to disk
            if Nf == 1
                mf.b(:, :) = b_k;
            else
                mf.b(:, :, kb:k_end) = b_k;
            end
            mf.latestFreqIdx = k_end;
            fprintf('[acbeam.algorithms.cbf]  written freqs %d–%d / %d\n', kb, k_end, Nf);
        end
    else
        % ------------------------------------------------------------------
        % GPU loop - Process vectorized by each frequency batch
        % ------------------------------------------------------------------
        for kb = k0:batchFreq:Nf
            k_end = min(kb + batchFreq - 1, Nf);

            % load and optionally process CSM slice
            CSM_k = acbeam.utils.to_device(CSM.CSM(:, :, kb:k_end), cfg);  % [M x M x batchFreq]

            % steering vector for this frequency batch (evaluated before diagonal removal if CW enabled)
            H_k = acbeam.steering.monopole(array, mesh, cfg, frequency=fvec(kb:k_end), normalized=true, verbose=false);
            H_k = apply_cw(CSM_k, H_k);                                    % [M x Ngrid x batchFreq]

            % process CSM: diagonal removal and HardWall discount
            CSM_k = apply_dr(CSM_k) .* DC;                                 % Apply Diag Remove and Discount

            % CBF: b(n,k) = h_k^H * CSM_k * h_k
            CH  = pagemtimes(CSM_k, H_k);                                  % [M x Ngrid x batchFreq]
            b_k = sum(conj(H_k) .* CH, 1);                                 % [1 x Ngrid x batchFreq]

            b_k = reshape(b_k, Ny, Nx, []);

            % Flush batch to disk
            if Nf == 1
                mf.b(:, :) = gather(b_k);
            else
                mf.b(:, :, kb:k_end) = gather(b_k);
            end
            mf.latestFreqIdx = k_end;
            fprintf('[acbeam.algorithms.cbf]  written freqs %d–%d / %d\n', kb, k_end, Nf);
        end
    end

    elapsed = toc(t0);
    fprintf('[acbeam.algorithms.cbf] Done in %.1f s. Saved to: %s\n', elapsed, save_path);
end