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
%     Delegated to acbeam.internal.AlgorithmRunner and CheckpointManager.
%     Results are written to a versioned v7.3 matfile [Ny x Nx x Nf] using
%     partial writes every saveBatch frequencies, preserving progress if interrupted.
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
%   acbeam.internal.AlgorithmRunner, acbeam.internal.CheckpointManager,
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
    % Execute via modular AlgorithmRunner
    % ------------------------------------------------------------------
    acbeam.internal.AlgorithmRunner.execute("CBF", @cbf_kernel, ...
        run_file, array, mesh, cfg, options);
end

% ----------------------------------------------------------------------
% Pure numerical CBF kernel: b(n,k) = h_k^H * CSM_k * h_k
% ----------------------------------------------------------------------
function b_k = cbf_kernel(CSM_k, H_k, ~)
    CH  = pagemtimes(CSM_k, H_k);
    b_k = sum(conj(H_k) .* CH, 1);
end