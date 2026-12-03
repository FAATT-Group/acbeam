function dbf(run_file, arg2, arg3, arg4, varargin)
% ACBEAM.ALGORITHMS.DBF  Dipole Beamforming (DBF) with prescribed dipole orientation.
%
% USAGE
%   acbeam.algorithms.dbf(run_file, array, mesh, cfg)
%   acbeam.algorithms.dbf(run_file, array, mesh, cfg, dipole_axis=[0; 0; 1])
%   acbeam.algorithms.dbf(run_file, array, mesh, cfg, data=raw_data)
%   acbeam.algorithms.dbf(run_file, data, array, mesh, cfg)
%   acbeam.algorithms.dbf(run_file, array, mesh, cfg, saveBatch=128)
%   acbeam.algorithms.dbf(run_file, array, mesh, cfg, startFrom="latestFreq")
%
% DESCRIPTION
%   Computes the source map b(n,f) for compact dipoles of known (fixed)
%   orientation:
%
%     b(n,f) = h(n,f)^H * CSM(f) * h(n,f)
%
%   where h is the convective dipole steering vector of
%   acbeam.steering.dipole (Liu et al. 2008, Eq. 26). The orientation is
%   prescribed by dipole_axis, either one direction for the whole grid or
%   one direction per grid point. Unknown orientations are not estimated.
%
%   CSM handling, preprocessing (diagonal removal, coherence weighting,
%   hard-wall correction), GPU execution and checkpointing follow
%   acbeam.algorithms.cbf. The dipole axis is part of the parameter
%   signature: resuming a file computed with another axis recomputes it.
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
%   data        (:,:) double      microphone time-series matrix [Nsamples x M]
%   dipole_axis double            dipole orientation [nx ny nz] or [Ngrid x 3]
%                                 (default: [0; 0; 1])
%   saveBatch   (1,1) double      frequencies per batch (default: 64)
%   startFrom   (1,1) string      "firstFreq" (default) | "latestFreq"
%
% OUTPUT
%   No direct return value. Saves:
%     <run_dir>/<run_name>/DBF/DBF_<...>.mat
%     Variables: b [Ny x Nx x Nf], fvec [1 x Nf], mesh, z, PSF, dipole_axis,
%                latestFreqIdx, meta
%   Note that the file name does not encode dipole_axis: runs with different
%   axes overwrite each other unless written to different folders.
%
% NOTES
%   The PSF stored in the file is the monopole PSF (acbeam.array.psf).
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.steering.dipole, acbeam.io.Checkpoint
%
% REFERENCES
%   Liu, Y., Quayle, A. R., Dowling, A. P., & Sijtsma, P. (2008).
%   Beamforming correction for dipole measurement using two-dimensional
%   microphone arrays. JASA, 124(1), 182-191.

    % ------------------------------------------------------------------
    % Argument parsing and dispatch
    % ------------------------------------------------------------------
    if nargin < 4
        error('acbeam:algorithms:dbf:minArgs', ...
            'Not enough input arguments. Minimum 4 arguments required: dbf(run_file, array, mesh, cfg).');
    end

    run_file = string(run_file);
    data = [];

    if isa(arg4, 'acbeam.config')
        array   = arg2;
        mesh    = arg3;
        cfg     = arg4;
        nv_args = varargin;
    elseif nargin >= 5 && isa(varargin{1}, 'acbeam.config')
        data    = arg2;
        array   = arg3;
        mesh    = arg4;
        cfg     = varargin{1};
        nv_args = varargin(2:end);
    else
        error('acbeam:algorithms:dbf:invalidArgs', ...
            'Invalid arguments. Expected dbf(run_file, array, mesh, cfg, ...) or dbf(run_file, data, array, mesh, cfg, ...).');
    end

    p = inputParser;
    p.FunctionName = 'acbeam.algorithms.dbf';
    addParameter(p, 'data', data, @(x) isnumeric(x) && ismatrix(x));
    addParameter(p, 'saveBatch', 64, @(x) isnumeric(x) && isscalar(x) && x > 0 && mod(x, 1) == 0);
    addParameter(p, 'startFrom', "firstFreq", @(x) ismember(string(x), ["firstFreq", "latestFreq"]));
    addParameter(p, 'dipole_axis', [0; 0; 1], @(x) isnumeric(x) && ~isempty(x));
    parse(p, nv_args{:});
    options = p.Results;
    options.startFrom = string(options.startFrom);

    caller = "acbeam.algorithms.dbf";

    % ------------------------------------------------------------------
    % Output file and checkpoint
    % ------------------------------------------------------------------
    [save_path, nameFile] = acbeam.utils.outputPath(run_file, "DBF", cfg);

    fvec = cfg.freqVector;
    Nf   = numel(fvec);
    Ny   = mesh.gridSize(1);
    Nx   = mesh.gridSize(2);

    meta = acbeam.io.Checkpoint.buildMeta("DBF", cfg, array, mesh, ...
        struct('dipole_axis', options.dipole_axis));
    ck = acbeam.io.Checkpoint(save_path, startFrom=options.startFrom, caller=caller, meta=meta, ...
        compress=~isfield(cfg.compute, 'compressOutput') || cfg.compute.compressOutput);
    ck.declare("b", [Ny Nx Nf], class="single", complex=true, progressDim=3);
    k0 = ck.prepare(Nf);

    if ck.isDone
        fprintf('[%s] All %d frequencies already computed. Skipping %s.\n', caller, Nf, nameFile);
        return;
    end

    % ------------------------------------------------------------------
    % CSM
    % ------------------------------------------------------------------
    if cfg.proc.CSMCalculus
        if isempty(options.data)
            acbeam.csm.build(run_file, cfg);
        else
            acbeam.csm.build(run_file, options.data, cfg);
        end
    end
    CSM = acbeam.csm.load(run_file, cfg, 'k', -1);

    if ck.isFresh
        PSF = acbeam.array.psf(array, mesh, cfg);
        ck.init(fvec=fvec, mesh=mesh, z=cfg.mesh.z, PSF=PSF, dipole_axis=options.dipole_axis);
        clear PSF;
    end

    cfg = acbeam.utils.resolveDevice(cfg, caller);

    % ------------------------------------------------------------------
    % Beamforming loop
    % ------------------------------------------------------------------
    batch = options.saveBatch;
    if k0 > 1
        fprintf('[%s] Resuming DBF loop from frequency %d/%d (batch=%d)...\n', caller, k0, Nf, batch);
    else
        fprintf('[%s] Starting DBF loop (%d frequencies, batch=%d)...\n', caller, Nf, batch);
    end
    t0 = tic;

    for kb = k0:batch:Nf
        k_end = min(kb + batch - 1, Nf);

        CSM_k = acbeam.utils.to_device(CSM.CSM(:, :, kb:k_end), cfg);              % [M x M x nf]
        H_k   = acbeam.steering.dipole(array, mesh, cfg, frequency=fvec(kb:k_end), ...
                    normalized=true, verbose=false, dipole_axis=options.dipole_axis); % [M x Ngrid x nf]
        [CSM_k, H_k] = acbeam.csm.preprocess(CSM_k, H_k, cfg);

        % Kernel: b(n,k) = h_k^H * CSM_k * h_k
        CH  = pagemtimes(CSM_k, H_k);
        b_k = sum(conj(H_k) .* CH, 1);

        ck.write(kb:k_end, b=reshape(b_k, Ny, Nx, []));
    end

    ck.finalize();
    fprintf('[%s] Done in %.1f s. Saved to: %s\n', caller, toc(t0), save_path);
end
