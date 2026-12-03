function cbf(run_file, arg2, arg3, arg4, varargin)
% ACBEAM.ALGORITHMS.CBF  Conventional Beamforming (CBF) algorithm.
%
% USAGE
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, data=raw_data)
%   acbeam.algorithms.cbf(run_file, data, array, mesh, cfg)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, saveBatch=128)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, startFrom="latestFreq")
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
%   Execution and Checkpointing:
%     Results are written to a v7.3 matfile [Ny x Nx x Nf] through
%     acbeam.io.Checkpoint, with partial writes every saveBatch frequencies,
%     so an interrupted run resumes with startFrom="latestFreq". A completed
%     file is skipped, and a file computed with different parameters is
%     recomputed.
%
%   This function is also the reference implementation for new methods:
%   copy it, keep the argument parsing, and replace the steering vector
%   and the two lines of the beamforming kernel.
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
%   saveBatch  (1,1) double   number of frequencies to process & save per batch (default: 64)
%   startFrom  (1,1) string   controls how the processing starts
%                             "firstFreq"  = starts from the first frequency (default)
%                             "latestFreq" = resumes from the latest saved frequency
% OUTPUT
%   No direct return value. Saves to matfile (default 'compact' naming style):
%     <run_dir>/<run_name>/CBF/CBF_<fs>k_ov<ov>_L<Lx>_<Ly>_d<dx>_<dy>_C<Cx>_<Cy>_z<z>.mat
%     Variables: b [Ny x Nx x Nf], fvec [1 x Nf], mesh, z, PSF, latestFreqIdx, meta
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
%   acbeam.io.Checkpoint, acbeam.csm.preprocess, acbeam.utils.resolveDevice,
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

    caller = "acbeam.algorithms.cbf";

    % ------------------------------------------------------------------
    % Output file and checkpoint
    % Checked before any CSM work, so completed runs exit immediately
    % ------------------------------------------------------------------
    [save_path, nameFile] = acbeam.utils.outputPath(run_file, "CBF", cfg);

    fvec = cfg.freqVector;
    Nf   = numel(fvec);
    Ny   = mesh.gridSize(1);
    Nx   = mesh.gridSize(2);

    ck = acbeam.io.Checkpoint(save_path, startFrom=options.startFrom, caller=caller, ...
        meta=acbeam.io.Checkpoint.buildMeta("CBF", cfg, array, mesh), ...
        compress=~isfield(cfg.compute, 'compressOutput') || cfg.compute.compressOutput);
    ck.declare("b", [Ny Nx Nf], class="single", complex=true, progressDim=3);
    k0 = ck.prepare(Nf);

    if ck.isDone
        fprintf('[%s] All %d frequencies already computed. Skipping %s.\n', caller, Nf, nameFile);
        return;
    end

    % ------------------------------------------------------------------
    % CSM: compute if requested, then open the matfile for partial reading
    % ------------------------------------------------------------------
    if cfg.proc.CSMCalculus
        if isempty(options.data)
            acbeam.csm.build(run_file, cfg);
        else
            acbeam.csm.build(run_file, options.data, cfg);
        end
    end
    CSM = acbeam.csm.load(run_file, cfg, 'k', -1);   % matfile, CSM [M x M x Nf]

    % ------------------------------------------------------------------
    % Fresh run: allocate the file and store the PSF. The PSF is released
    % right after, so the [Ny x Nx x Nf] array does not stay resident
    % during the beamforming loop
    % ------------------------------------------------------------------
    if ck.isFresh
        PSF = acbeam.array.psf(array, mesh, cfg);
        ck.init(fvec=fvec, mesh=mesh, z=cfg.mesh.z, PSF=PSF);
        clear PSF;
    end

    cfg = acbeam.utils.resolveDevice(cfg, caller);

    % ------------------------------------------------------------------
    % Beamforming loop: one batch of frequencies per iteration, written to
    % disk at the end of each batch
    % ------------------------------------------------------------------
    batch = options.saveBatch;
    if k0 > 1
        fprintf('[%s] Resuming CBF loop from frequency %d/%d (batch=%d)...\n', caller, k0, Nf, batch);
    else
        fprintf('[%s] Starting CBF loop (%d frequencies, batch=%d)...\n', caller, Nf, batch);
    end
    t0 = tic;

    for kb = k0:batch:Nf
        k_end = min(kb + batch - 1, Nf);

        CSM_k = acbeam.utils.to_device(CSM.CSM(:, :, kb:k_end), cfg);              % [M x M x nf]
        H_k   = acbeam.steering.monopole(array, mesh, cfg, ...
                    frequency=fvec(kb:k_end), normalized=true, verbose=false);      % [M x Ngrid x nf]
        [CSM_k, H_k] = acbeam.csm.preprocess(CSM_k, H_k, cfg);

        % Kernel: b(n,k) = h_k^H * CSM_k * h_k
        CH  = pagemtimes(CSM_k, H_k);                                               % [M x Ngrid x nf]
        b_k = sum(conj(H_k) .* CH, 1);                                              % [1 x Ngrid x nf]

        ck.write(kb:k_end, b=reshape(b_k, Ny, Nx, []));
    end

    ck.finalize();
    fprintf('[%s] Done in %.1f s. Saved to: %s\n', caller, toc(t0), save_path);
end
