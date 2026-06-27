function cbf(run_file, array, mesh, cfg, options)
% ACBEAM.ALGORITHMS.CBF  Conventional Beamforming (CBF) algorithm.
%
% USAGE
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg)
%   acbeam.algorithms.cbf(run_file, array, mesh, cfg, saveBatch=64)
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
%   Processing options (all controlled via cfg):
%     - CSM computation or load from file  (cfg.proc.CSMCalculus)
%     - CSM diagonal removal               (cfg.proc.DiagonalRemove)
%     - Coherence weighting                (cfg.proc.CW)
%     - PSF normalization                  (cfg.proc.PSFNorm)
%     - GPU acceleration                   (cfg.compute.use_gpu)
%
%   Conditional branches (DiagonalRemove, CW, PSFNorm) are resolved
%   via function handles BEFORE the frequency loop — no if-statements
%   inside the loop.
%
%   Results are written to a single v7.3 matfile [Ny x Nx x Nf] using
%   partial writes every saveBatch frequencies, so progress is preserved
%   if the run is interrupted.
%
% INPUT
%   run_file  (1,1) string        path to raw data .mat (resolves CSM path)
%   array     (:,3) double        microphone positions [x y z]            [m]
%   mesh      struct              scan plane grid (acbeam.mesh.build)
%   cfg       (1,1) acbeam.config configuration object
%
% OPTIONS (name-value)
%   saveBatch  (1,1) double   number of frequencies to accumulate before
%                             writing to disk (default: 64)
%                             lower  = safer against interruption, slower I/O
%                             higher = faster I/O, more RAM used per batch
%   startFrom  (1,1) string   controls how the processing starts    
%                             "firstFreq"  = starts from the first
%                             frequency (default)
%                             "latestFreq" = resumes from the latest saved frequency
% OUTPUT
%   No direct output. Saves:
%     <run_dir>/<run_name>/CBF/CBF_<fs>Hz_Overlap_<ov>_<name>.mat
%     Variables: b [Ny x Nx x Nf], fvec [1 x Nf]
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.proc.DiagonalRemove = 1;
%   cfg.proc.PSFNorm        = 1;
%   cfg.compute.use_gpu     = true;
%   mesh  = acbeam.mesh.build(cfg);
%   acbeam.algorithms.cbf('data/run01.mat', array, mesh, cfg);
%   acbeam.algorithms.cbf('data/run01.mat', array, mesh, cfg, saveBatch=128);
%
% SEE ALSO
%   acbeam.csm.build, acbeam.csm.load, acbeam.steering.monopole,
%   acbeam.array.psf, acbeam.csm.diag_remove, acbeam.csm.coherence_weighting
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.

    arguments (Input)
        run_file (1,1) string {mustBeFile}
        array    (:,3) double
        mesh     struct
        cfg      (1,1) acbeam.config
        options.saveBatch (1,1) double {mustBePositive, mustBeInteger} = 64
        options.startFrom (1,1) string {mustBeMember(options.startFrom, ...
        ["firstFreq","latestFreq"])} = 'firstFreq'
    end

    % ------------------------------------------------------------------
    % Resolve output path
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    dirpathCBF = fullfile(filepath, name, 'CBF');
    [~,~,~]= mkdir(dirpathCBF);

    nameCBF = acbeam.utils.filename(cfg,name, 'CBF');
    % nameCBF   = sprintf(['CBF_%dHz_Overlap_%.2f_' ...
    %                      'Lxy_%.3f_%.3fm_dxy_%.3f_%.3fm_Cxy_%.3f_%.3f_z_%.3fm' ...
    %                      '_%s.mat'], ...
    %                     cfg.freq.SampleRate, cfg.freq.BlockOverlap, ...
    %                     cfg.mesh.Lx,cfg.mesh.Ly,cfg.mesh.gridx,cfg.mesh.gridy,...
    %                     cfg.mesh.Cx,cfg.mesh.Cy,cfg.mesh.z,...
    %                     name);
    save_path = fullfile(dirpathCBF, nameCBF);
    
    if ~exist(save_path,"file")
        options.startFrom = 'firstFreq';
    end
    % ------------------------------------------------------------------
    % Parameters
    % ------------------------------------------------------------------
    fvec  = cfg.freqVector;
    Nf    = numel(fvec);
    Ny    = mesh.gridSize(1);
    Nx    = mesh.gridSize(2);
    Ngrid = Ny * Nx;

    % ------------------------------------------------------------------
    % CSM — compute if requested, then load matfile objetc to partial reading
    % ------------------------------------------------------------------
    if cfg.proc.CSMCalculus
        acbeam.csm.build(run_file, cfg);
    end
    CSM = acbeam.csm.load(run_file, cfg,'k',-1);   % [M x M x Nf]

    % ------------------------------------------------------------------
    % Steering vector — [M x Ngrid x Nf]
    % Computed on GPU if enabled (handled inside monopole)
    % ------------------------------------------------------------------
    H = acbeam.steering.monopole(array, mesh, cfg, normalized=false);
    
    w = warning('query','last');   % retorna struct com fields identifier, message, etc.
    if ~isempty(w)
        id = w.identifier;
        warning('off', id);
    end
    % ------------------------------------------------------------------
    % PSF computation
    % ------------------------------------------------------------------
    
    if isequal(options.startFrom,'firstFreq')
        PSF = acbeam.array.psf(array, mesh, cfg);   % [Ny x Nx x Nf]
    end
    % ------------------------------------------------------------------
    % GPU setup
    % ------------------------------------------------------------------
    use_gpu = cfg.compute.use_gpu;
    if use_gpu
        try
            g = gpuArray(ones(2));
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

    % HardWall - Discount -6dB if the antenna are posioned on wall
    DC = 1;
    if cfg.proc.HardWall
        DC = 10^(-0.6);
    end

    % Denominator calculation for conventional beamforming
    % If DiagonalRemove is true, use legacy denominator: sum(A)^2 - sum(A^2)
    % If DiagonalRemove is false, use standard denominator: sum(A^2)
    A = abs(H(:,:,1)); % Amplitude is frequency-independent
    if cfg.proc.DiagonalRemove
        den = sum(A, 1).^2 - sum(A.^2, 1);
    else
        den = sum(A.^2, 1);
    end
    den_col = den.'; % [Ngrid x 1]

    % ------------------------------------------------------------------
    % Pre-allocate output matfile — enables partial writes per batch
    % File is created immediately so partial results survive interruption
    % ------------------------------------------------------------------
    mf          = matfile(save_path, 'Writable', true);
    
    k0 = 1;  % Initialize starting frequency index
    switch options.startFrom
        case 'firstFreq' % Write only if was 
            mf.b        = complex(zeros(Ny, Nx, Nf, 'single'));   % pre-allocate full array on disk
            mf.fvec     = fvec;
            mf.mesh     = mesh;
            mf.z        = cfg.mesh.z;
            mf.PSF      = gather(PSF);
            mf.latestFreqIdx = k0;
        case 'latestFreq'
            k0 = mf.latestFreqIdx;
        otherwise
            error('[acbeam.algorithms.cbf] ')
    end

    % batch accumulator — flushed to disk every saveBatch frequencies
    batch      = options.saveBatch;
    b_batch    = zeros(Ny, Nx, batch, 'single');
    batch_start = 1;   

    % ------------------------------------------------------------------
    % Beamforming loop — no if-statements inside
    % ------------------------------------------------------------------
    fprintf('[acbeam.algorithms.cbf] Starting CBF loop (%d frequencies, batch=%d)...\n', Nf, batch);
    t0 = tic;
    
    if ~use_gpu
        % ------------------------------------------------------------------
        % CPU loop - Use batch buffer to acumulate results
        % ------------------------------------------------------------------
        for k = k0:Nf
            % load and optionally process CSM slice
            CSM_k = CSM.CSM(:,:,k);                                         % [M x M]
            CSM_k = apply_dr(CSM_k).*DC;                                    % Apply Diag Remove and Discount
            
            % steering vector for this frequency — never modify H in-place
            H_k = H(:,:,k); 
            H_k = apply_cw(CSM_k, H_k);      % [M x Ngrid]
            
            % CBF: b(n,k) =  h_k^H * CSM_k * h_k 
            % computed as column-wise dot product to avoid [Ngrid x Ngrid]
            CH  = CSM_k * H_k;                               % [M x Ngrid]
            b_k = sum(conj(H_k) .* CH, 1).';                 % [Ngrid x 1]
            b_k = b_k ./ den_col;                            % Apply denominator normalization
            
            % accumulate into batch buffer
            batch_idx            = mod(k-1, batch) + 1;
            b_batch(:,:,batch_idx) = reshape(b_k, Ny, Nx);
    
            % flush batch to disk when full or at last frequency
            if batch_idx == batch || k == Nf
                k_start = batch_start;
                k_end   = k;
                n_write = k_end - k_start + 1;
                mf.b(:,:,k_start:k_end) = b_batch(:,:,1:n_write);
                batch_start = k + 1;
                mf.latestFreqIdx = k_end;
                fprintf('[acbeam.algorithms.cbf]  written freqs %d–%d / %d\n', k_start, k_end, Nf);
            end
        end
    else
        % ------------------------------------------------------------------
        % GPU loop - Process vectorized by each frequency batch
        % ------------------------------------------------------------------
        batchFreq = options.saveBatch;
        for kb = k0:batchFreq:Nf
            
            % get final index 
            k_end = min(kb + batchFreq - 1, Nf);
            
            % load and optionally process CSM slice
            CSM_k = acbeam.utils.to_device(CSM.CSM(:,:,kb:k_end),cfg);      % [M x M x batchFreq]
            CSM_k = apply_dr(CSM_k).*DC;                                    % Apply Diag Remove and Discount

            % steering vector for this frequency — never modify H in-place 
            H_k   = H(:,:,kb:k_end);
            H_k = apply_cw(CSM_k, H_k);                                     % [M x Ngrid x batchFreq]
        
            % CBF: b(n,k) =  h_k^H * CSM_k * h_k 
            % computed as column-wise dot product to avoid [Ngrid x Ngrid]
            CH = pagemtimes(CSM_k, H_k);                                    % [M x Ngrid x batchFreq]
            b_k = sum(conj(H_k).*CH,1);                                     % [1 x Ngrid x batchFreq]
            b_k = b_k ./ den;                                               % Apply denominator normalization
        
            b_k = reshape(b_k, Ny, Nx, []);
            
            % Flush batch to disk
            mf.b(:,:,kb:k_end) = gather(b_k);
            mf.latestFreqIdx = k_end;
            fprintf('[acbeam.algorithms.cbf]  written freqs %d–%d / %d\n', kb, k_end, Nf);
        end
        
    end

    elapsed = toc(t0);
    fprintf('[acbeam.algorithms.cbf] Done in %.1f s. Saved to: %s\n', elapsed, save_path);

end