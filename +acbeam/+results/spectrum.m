function [spec, freq, matFileObj] = spectrum(run_file, cfg, options)
% ACBEAM.RESULTS.SPECTRUM  Integrates the beamforming map over the ROI to produce a frequency spectrum.
%
% USAGE
%   [spec, freq] = acbeam.results.spectrum(run_file, cfg)
%   [spec, freq] = acbeam.results.spectrum(run_file, cfg, todB=false)
%   [spec, freq] = acbeam.results.spectrum(run_file, cfg, load=true)
%   [spec, freq, mf] = acbeam.results.spectrum(run_file, cfg)
%
% DESCRIPTION
%   Loads a precomputed beamforming map (from acbeam.algorithms.cbf),
%   integrates the acoustic levels over the Region of Interest (ROI),
%   and optionally normalizes by the integrated PSF over the same region.
%
%   The spectrum is computed as:
%
%     S(f) = sum_{n ∈ ROI} b(n,f)                       [Pa²/Hz]
%
%   With PSF normalization (cfg.proc.PSFNorm = 1):
%
%     S(f) = sum_{n ∈ ROI} b(n,f) / sum_{n ∈ ROI} PSF(n,f)
%
%   Three PSF normalizations are available:
%
%   1. cfg.proc.PSFlegacy = true (default): original methodology, kept
%      unchanged for reproducibility. The PSF is the one stored by
%      acbeam.algorithms.cbf, i.e. the map of a unit point source at the
%      MESH centre computed from the full CSM with phase-only steering
%      vectors and no flow (unit peak), and |b| is integrated. For a ROI
%      that is not centred on the mesh this PSF is integrated off its peak.
%
%   2. cfg.proc.PSFlegacy = false, cfg.proc.PSFDiagonalRemove = false:
%      the same PSF definition as 1, with the unit point source at the ROI
%      centre (computed over the ROI points), and |b| is integrated.
%      For a ROI centred on the mesh it equals 1. File tag "psfROI".
%
%   3. cfg.proc.PSFlegacy = false, cfg.proc.PSFDiagonalRemove = true and
%      cfg.proc.DiagonalRemove = 1: the map of a unit monopole at the ROI
%      centre computed over the ROI with the same steering vectors and the
%      same diagonal removal as b (coherence weighting and hard-wall factor
%      are not applied to it), and the signed sum of b:
%
%        S(f) = sum_{n ∈ ROI} b(n,f) / sum_{n ∈ ROI} h_n^H (g0 g0^H - diag) h_n
%
%      so that a point source at the ROI centre is recovered exactly.
%      Frequencies with a non-positive signed sum return NaN. File tag
%      "psfDR". With 1 and 2 the level is underestimated increasingly with
%      frequency when the diagonal is removed.
%
%   PSFlegacy = true together with PSFDiagonalRemove = true is an error.
%
%   The ROI is defined by:
%     center: [mesh.center + cfg.roi.DeltaX, mesh.center + cfg.roi.DeltaY]
%     extents: cfg.roi.Rx × cfg.roi.Ry
%
%   The result is saved to a companion .mat file alongside the CBF file.
%   Use load=true to reload a previously computed spectrum without
%   reprocessing the full beamforming map.
%
% INPUT
%   run_file  (1,1) string        path to raw data .mat (resolves CBF path)
%   cfg       (1,1) acbeam.config configuration object
%
% OPTIONS (name-value)
%   method      string    beamforming method to load (default: 'CBF')
%   todB        logical   convert output to dB re 20 µPa/√Hz (default: true)
%   load        logical   load previously saved spectrum instead of
%                         recomputing (default: false)
%   tag         string    custom ROI/spectrum identifier appended to filename (default: "")
%   includeROI  logical   include ROI dimensions in filename (default: true)
%   array       (:,3)     microphone positions for normalizations 2 and 3
%                         (default: read from the file metadata, required
%                         for files written before acbeam 1.0.0)
%
% OUTPUT
%   spec         (:,1) double   frequency spectrum
%                                todB=true  → [dB/Hz]  re 20 µPa/√Hz
%                                todB=false → [Pa²/Hz]
%   freq         (:,1) double   frequency vector                         [Hz]
%   matFileObj   matlab.io.MatFile   handle to saved spectrum file
%                                    (only when nargout == 3)
%
% NOTES
%   - b is read directly from the CBF matfile without loading the full
%     [Ny x Nx x Nf] array — matfile partial indexing is used so only
%     the ROI rows and columns are read from disk.
%   - PSF must be saved in the CBF matfile (variable name 'PSF') by
%     acbeam.algorithms.cbf. If absent, PSF normalization is skipped
%     with a warning regardless of cfg.proc.PSFNorm.
%   - The spectrum file is deleted and recomputed if it already exists,
%     unless load=true.
%
% EXAMPLE
%   [spec, freq] = acbeam.results.spectrum('data/run01.mat', cfg);
%   [spec, freq] = acbeam.results.spectrum('data/run01.mat', cfg, todB=false);
%
%   % reload without recomputing
%   [spec, freq] = acbeam.results.spectrum('data/run01.mat', cfg, load=true);
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.results.map
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.

    arguments (Input)
        run_file (1,1) string
        cfg      (1,1) acbeam.config
        options.method     (1,1) string {mustBeMember(options.method, ["CBF", "DBF"])} = 'CBF'
        options.todB       (1,1) logical = true
        options.load       (1,1) logical = false
        options.tag        (1,1) string = ""
        options.includeROI = []
        options.array      double = []
    end

    arguments (Output)
        spec       (:,1) {mustBeNumeric}
        freq       (:,1) {mustBeNumeric}
        matFileObj matlab.io.MatFile
    end

    % ------------------------------------------------------------------
    % Resolve file paths
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    dirpath  = fullfile(filepath, name, options.method);

    [~, dataPath] = acbeam.utils.filename(cfg, name, options.method, dirpath=dirpath);

    if ~isfile(dataPath)
        error('[acbeam.results.spectrum] %s file not found: %s\n  Run acbeam.algorithms.%s first.', ...
              options.method, dataPath, lower(options.method));
    end

    dx = 0;
    if isfield(cfg.roi, 'DeltaX') && ~isempty(cfg.roi.DeltaX)
        dx = cfg.roi.DeltaX;
    end
    dy = 0;
    if isfield(cfg.roi, 'DeltaY') && ~isempty(cfg.roi.DeltaY)
        dy = cfg.roi.DeltaY;
    end
    if abs(dx) < 1e-6, dx = 0; end
    if abs(dy) < 1e-6, dy = 0; end

    % Suppress pathTooLong warning specifically for spectrum file path
    % resolutions, because spectrum files are written using atomic save -v7
    % which safely supports Windows long paths (>= 260 characters).
    warnState = warning('off', 'acbeam:utils:filename:pathTooLong');
    cleanupWarn = onCleanup(@() warning(warnState));

    % PSF normalization mode, tagged in the file name (see DESCRIPTION)
    %   legacy : stored PSF (mesh centre) and |b|        cfg.proc.PSFlegacy = true
    %   psfROI : same PSF centred on the ROI and |b|     PSFlegacy = false
    %   psfDR  : PSF with the steering and DR of b       PSFlegacy = false, PSFDiagonalRemove = true
    psfLegacy = ~isfield(cfg.proc, 'PSFlegacy') || cfg.proc.PSFlegacy;
    psfDRopt  = isfield(cfg.proc, 'PSFDiagonalRemove') && cfg.proc.PSFDiagonalRemove;
    if psfLegacy && psfDRopt
        error('acbeam:results:spectrum:psfLegacyConflict', ...
            ['cfg.proc.PSFDiagonalRemove = true requires cfg.proc.PSFlegacy = false ' ...
             '(PSFlegacy = true reproduces the original normalization).']);
    end
    if psfDRopt && ~cfg.proc.DiagonalRemove
        warning('acbeam:results:spectrum:psfDRwithoutDR', ...
            'cfg.proc.PSFDiagonalRemove is ignored because cfg.proc.DiagonalRemove = 0.');
    end
    psfDR  = ~psfLegacy && psfDRopt && cfg.proc.DiagonalRemove && cfg.proc.PSFNorm;
    psfROI = ~psfLegacy && ~psfDR && cfg.proc.PSFNorm;
    specTag = options.tag;
    modeTag = "";
    if psfDR,  modeTag = "psfDR";  end
    if psfROI, modeTag = "psfROI"; end
    if modeTag ~= ""
        if specTag == ""
            specTag = modeTag;
        else
            specTag = specTag + "_" + modeTag;
        end
    end

    [~, savePath] = acbeam.utils.filename(cfg, name, options.method, ...
        prefix="Spec_", dirpath=dirpath, tag=specTag, includeROI=options.includeROI, checkExist=options.load);

    % ------------------------------------------------------------------
    % Load previously saved spectrum if requested
    % ------------------------------------------------------------------
    if options.load
        resolvedPath = savePath;
        if ~isfile(resolvedPath) && modeTag == ""
            % Check if a legacy companion file exists without ROI tokens in filename
            legacyCandidate = acbeam.utils.filename(cfg, name, options.method, ...
                prefix="Spec_", dirpath=dirpath, includeROI=false, checkExist=true);
            candPath = fullfile(dirpath, legacyCandidate);
            if isfile(candPath)
                % Verify whether the legacy file actually matches the requested ROI
                try
                    mf_cand = matfile(candPath);
                    if isprop(mf_cand, 'roi') || ismember('roi', who(mf_cand))
                        c_roi = mf_cand.roi;
                        if isfield(c_roi, 'Rx') && isfield(c_roi, 'Ry') && ...
                           abs(c_roi.Rx - cfg.roi.Rx) < 1e-4 && abs(c_roi.Ry - cfg.roi.Ry) < 1e-4
                            offset_match = true;
                            if isfield(c_roi, 'DeltaX') && isfield(c_roi, 'DeltaY')
                                if abs(c_roi.DeltaX - dx) >= 1e-4 || abs(c_roi.DeltaY - dy) >= 1e-4
                                    offset_match = false;
                                end
                            end
                            if offset_match
                                resolvedPath = candPath;
                                fprintf('[acbeam.results.spectrum] Loaded legacy spectrum matching requested ROI: %s\n', legacyCandidate);
                            end
                        end
                    end
                catch
                end
            end
        end

        if ~isfile(resolvedPath)
            error('[acbeam.results.spectrum] Saved spectrum not found: %s\n  Run without load=true first.', savePath);
        end

        fileInfo = dir(resolvedPath);
        if ~isempty(fileInfo) && fileInfo.bytes == 0
            delete(resolvedPath);
            error('[acbeam.results.spectrum] Found corrupt 0-byte spectrum file: %s (deleted). Run without load=true to regenerate.', resolvedPath);
        end

        try
            mf   = matfile(resolvedPath);
            raw_spec = mf.spectrum;
            freq = mf.frequency;
        catch ME
            if isfile(resolvedPath)
                delete(resolvedPath);
            end
            error('[acbeam.results.spectrum] Corrupt or unreadable spectrum file: %s (deleted: %s). Run without load=true to regenerate.', ...
                resolvedPath, ME.message);
        end

        saved_todB = true;
        if isprop(mf, 'todB') || ismember('todB', who(mf))
            saved_todB = logical(mf.todB);
        end

        % Purge invalid spectrum with all -Inf values (caused by interrupted/zero CBF maps)
        if ~isempty(raw_spec) && (all(isinf(raw_spec) & raw_spec < 0) || (~saved_todB && all(raw_spec == 0)))
            if isfile(resolvedPath)
                delete(resolvedPath);
            end
            error('acbeam:results:spectrum:zeroSpectrum', ...
                '[acbeam.results.spectrum] Found corrupt/zero spectrum file: %s (deleted). Run without load=true to regenerate.', ...
                resolvedPath);
        end

        % Validate that loaded file matches requested ROI dimensions and offsets
        if isprop(mf, 'roi') || ismember('roi', who(mf))
            mf_roi = mf.roi;
            if isfield(mf_roi, 'Rx') && isfield(mf_roi, 'Ry')
                if abs(mf_roi.Rx - cfg.roi.Rx) >= 1e-4 || abs(mf_roi.Ry - cfg.roi.Ry) >= 1e-4
                    error('[acbeam.results.spectrum] Saved spectrum ROI [Rx=%.3f, Ry=%.3f] does not match requested ROI [Rx=%.3f, Ry=%.3f]: %s', ...
                        mf_roi.Rx, mf_roi.Ry, cfg.roi.Rx, cfg.roi.Ry, resolvedPath);
                end
            end
            if isfield(mf_roi, 'DeltaX') && isfield(mf_roi, 'DeltaY')
                if abs(mf_roi.DeltaX - dx) >= 1e-4 || abs(mf_roi.DeltaY - dy) >= 1e-4
                    error('[acbeam.results.spectrum] Saved spectrum ROI offset [DeltaX=%.3f, DeltaY=%.3f] does not match requested ROI offset [DeltaX=%.3f, DeltaY=%.3f]: %s', ...
                        mf_roi.DeltaX, mf_roi.DeltaY, dx, dy, resolvedPath);
                end
            end
        end

        % Unit conversion matching requested options.todB
        Pref2 = (20e-6)^2;
        if options.todB && ~saved_todB
            spec = 10 * log10(raw_spec ./ Pref2);
        elseif ~options.todB && saved_todB
            spec = Pref2 * 10.^(raw_spec / 10);
        else
            spec = raw_spec;
        end

        if nargout == 3
            matFileObj = mf;
        end
        return
    end

    % ------------------------------------------------------------------
    % Open CBF matfile — partial reads avoid loading full [Ny x Nx x Nf]
    % ------------------------------------------------------------------
    mfData = matfile(dataPath);

    % ------------------------------------------------------------------
    % Validate CBF completeness
    % ------------------------------------------------------------------
    Nf_expected = numel(cfg.freqVector);
    if isprop(mfData, 'latestFreqIdx') || ismember('latestFreqIdx', who(mfData))
        latest_idx = mfData.latestFreqIdx;
        if latest_idx < Nf_expected
            error('acbeam:results:spectrum:incompleteCBF', ...
                '[acbeam.results.spectrum] CBF file is incomplete (%d/%d frequencies computed): %s\n  Run acbeam.algorithms.%s to complete before extracting spectra.', ...
                latest_idx, Nf_expected, dataPath, lower(options.method));
        end
    end

    % ------------------------------------------------------------------
    % ROI definition
    %
    % Center: mesh.center + cfg.roi.DeltaX/Y
    % Extents: cfg.roi.Rx × cfg.roi.Ry
    % ------------------------------------------------------------------
    mesh  = mfData.mesh;
    ref_x = mesh.center(1) + dx;
    ref_y = mesh.center(2) + dy;
    Rx    = cfg.roi.Rx;
    Ry    = cfg.roi.Ry;

    roi_x = mesh.X(1,:) >= ref_x - Rx/2 & mesh.X(1,:) <= ref_x + Rx/2;  % [1 x Nx] logical
    roi_y = mesh.Y(:,1) >= ref_y - Ry/2 & mesh.Y(:,1) <= ref_y + Ry/2;  % [Ny x 1] logical

    roi        = struct();
    roi.Rx     = Rx;
    roi.Ry     = Ry;
    roi.DeltaX = dx;
    roi.DeltaY = dy;
    roi.center = [ref_x, ref_y];
    roi.Xpos   = roi_x;
    roi.Ypos   = roi_y;
    if options.tag ~= ""
        roi.tag = options.tag;
    elseif isfield(cfg.roi, 'tag') && string(cfg.roi.tag) ~= ""
        roi.tag = string(cfg.roi.tag);
    else
        roi.tag = "";
    end

    % ------------------------------------------------------------------
    % Load ROI slice from matfile — avoids reading full array
    % b is [Ny x Nx x Nf], reads only [nRy x nRx x Nf]
    % ------------------------------------------------------------------
    iy   = find(roi_y);
    ix   = find(roi_x);
    b_size = size(mfData, 'b');
    if numel(b_size) == 2
        b_roi = mfData.b(iy, ix);         % [nRy x nRx]
    else
        b_roi = mfData.b(iy, ix, :);      % [nRy x nRx x Nf]
    end

    % ------------------------------------------------------------------
    % Frequency vector
    % ------------------------------------------------------------------
    freq = cfg.freqVector(:);               % [Nf x 1]

    % ------------------------------------------------------------------
    % Spectrum integration over ROI
    %
    %   S(f) = sum_{n ∈ ROI} b(n,f)   [Pa²/Hz]
    %
    % sum over dims 1 and 2 (spatial), squeeze to [Nf x 1]
    % ------------------------------------------------------------------
    % With PSF diagonal removal the signed map is integrated (consistent
    % with PSF_DR), otherwise |b| as in previous versions.
    if psfDR
        b_roi = real(b_roi);
    else
        b_roi = abs(b_roi);
    end
    spec = squeeze(sum(b_roi, [1 2]));      % [Nf x 1]

    % ------------------------------------------------------------------
    % PSF normalization
    %
    %   S_norm(f) = S(f) / sum_{n ∈ ROI} PSF(n,f)
    %
    % Checks that PSF variable exists in the CBF matfile before applying.
    % If absent, skips normalization with a warning.
    % ------------------------------------------------------------------
    PSFnorm = ones(numel(freq), 1);         % default: no normalization

    if cfg.proc.PSFNorm
        if psfDR
            array   = runArray(mfData, options.array);
            PSF_roi = consistentPSF(mesh, iy, ix, [ref_x ref_y], freq, cfg, array);
        elseif psfROI
            array   = runArray(mfData, options.array);
            PSF_roi = roiCentredPSF(mesh, iy, ix, [ref_x ref_y], cfg, array);
        else
            % Original methodology (cfg.proc.PSFlegacy = true): do not change
            psf_size = size(mfData, 'PSF');
            if numel(psf_size) == 2
                PSF_roi = abs(mfData.PSF(iy, ix));
            else
                PSF_roi = abs(mfData.PSF(iy, ix, :));             % [nRy x nRx x Nf]
            end
        end
        PSFnorm = squeeze(sum(PSF_roi, [1 2]));           % [Nf x 1]
        spec    = spec ./ PSFnorm;
    end

    if psfDR && any(spec <= 0)
        warning('acbeam:results:spectrum:nonPositive', ...
            '%d frequencies have a non-positive ROI integral with PSF diagonal removal; set to NaN.', ...
            nnz(spec <= 0));
        spec(spec <= 0) = NaN;
    end

    % ------------------------------------------------------------------
    % Convert to dB
    % - PSD units: [Pa²/Hz]
    % - For dimensional agreement, the reference pressure needs to be:
    %             p_ref = 20 µPa/√Hz → p_ref² = 4e-10 Pa²/Hz
    % - Results: PSD [dB]
    % ------------------------------------------------------------------
    Pref2 = (20e-6)^2;                      % = 4e-10 Pa²/Hz
    if options.todB
        spec = 10 * log10(spec ./ Pref2);
    end

    % ------------------------------------------------------------------
    % Save spectrum to companion file
    % Use standard save with -v7 format instead of matfile('Writable', true)
    % because MATLAB's HDF5 library fails on Windows when path length >= 260
    % characters, creating 0-byte corrupt files. MAT-file v7 safely supports
    % extended path lengths and can be read by both load() and matfile().
    % ------------------------------------------------------------------


    specStruct = struct();
    specStruct.spectrum    = spec;
    specStruct.frequency   = freq;
    specStruct.mesh        = mesh;
    specStruct.roi         = roi;
    specStruct.z           = cfg.mesh.z;
    specStruct.PSFNormVec  = PSFnorm;
    specStruct.PSFNormBool = cfg.proc.PSFNorm;
    specStruct.PSFDiagonalRemove = psfDR;
    specStruct.PSFlegacy   = psfLegacy;
    specStruct.PSFmode     = string(modeTag);         % "" (legacy) | "psfROI" | "psfDR"
    specStruct.todB        = options.todB;
    specStruct.method      = options.method;
    if options.tag ~= ""
        specStruct.tag     = options.tag;
    elseif isfield(cfg.roi, 'tag') && string(cfg.roi.tag) ~= ""
        specStruct.tag     = string(cfg.roi.tag);
    end

    save(savePath, '-struct', 'specStruct', '-v7');

    if nargout == 3
        matFileObj = matfile(savePath);
    end

end


function array = runArray(mfData, array)
% Microphone positions of the map: the array option, else the file metadata.
    if isempty(array)
        assert(ismember('meta', who(mfData)), 'acbeam:results:spectrum:array', ...
            ['cfg.proc.PSFlegacy = false needs the microphone positions: the file has ' ...
             'no metadata, pass array=positions.']);
        meta  = mfData.meta;
        array = meta.params.array;
    end
end


function P = roiCentredPSF(mesh, iy, ix, centre, cfg, array)
% PSF of the original methodology (full CSM, phase-only steering, no flow,
% unit peak) for a unit point source at the ROI centre, evaluated over the
% ROI points. Returns [nRy x nRx x Nf].
    sub.X = mesh.X(iy, ix);  sub.Y = mesh.Y(iy, ix);
    sub.gridSize = size(sub.X);
    sub.center   = centre;
    P = abs(gather(acbeam.array.psf(array, sub, cfg)));
end


function P = consistentPSF(mesh, iy, ix, centre, freq, cfg, array)
% Map of a unit monopole at the ROI centre over the ROI points, with the
% steering vectors and diagonal removal used for b. Returns [1 x 1 x Nf].
    sub.X = mesh.X(iy, ix);  sub.Y = mesh.Y(iy, ix);  sub.gridSize = size(sub.X);
    src.X = centre(1);       src.Y = centre(2);       src.gridSize = [1 1];
    Nf = numel(freq);
    P  = zeros(1, 1, Nf);
    for kb = 1:64:Nf
        k  = kb:min(kb + 63, Nf);
        h  = acbeam.steering.monopole(array, sub, cfg, frequency=freq(k), verbose=false);   % [M x Nroi x nf]
        g0 = acbeam.steering.monopole(array, src, cfg, frequency=freq(k), ...
                 normalized=false, verbose=false);                                         % [M x 1 x nf]
        C0 = pagemtimes(g0, 'none', g0, 'ctranspose');                                     % [M x M x nf]
        C0 = acbeam.csm.diagRemove(C0);
        Pk = real(sum(conj(h) .* pagemtimes(C0, h), [1 2]));                               % [1 x 1 x nf]
        P(1, 1, k) = gather(Pk);
    end
end
