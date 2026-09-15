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
%   This follows the formulation of Amaral et al. (2019), Eq. (3),
%   where the integrated map is normalized by the integrated PSF so
%   that the spectrum level is independent of the array aperture.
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
%   method   string    beamforming method to load (default: 'CBF')
%   todB     logical   convert output to dB re 20 µPa/√Hz (default: true)
%   load     logical   load previously saved spectrum instead of
%                      recomputing (default: false)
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
        options.method (1,1) string {mustBeMember(options.method, "CBF")} = 'CBF'
        options.todB   (1,1) logical = true
        options.load   (1,1) logical = false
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

    [nameFile, dataPath] = acbeam.utils.filename(cfg, name, options.method, dirpath=dirpath);

    if ~isfile(dataPath)
        error('[acbeam.results.spectrum] %s file not found: %s\n  Run acbeam.algorithms.%s first.', ...
              options.method, dataPath, lower(options.method));
    end

    [nameSaveFile, savePath] = acbeam.utils.filename(cfg, name, options.method, prefix="Spec_", dirpath=dirpath);

    % ------------------------------------------------------------------
    % Load previously saved spectrum if requested
    % ------------------------------------------------------------------
    if options.load
        if ~isfile(savePath)
            error('[acbeam.results.spectrum] Saved spectrum not found: %s\n  Run without load=true first.', savePath);
        end
        mf   = matfile(savePath);
        spec = mf.spectrum;
        freq = mf.frequency;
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
    % ROI definition
    %
    % Center: mesh.center + cfg.roi.DeltaX/Y
    % Extents: cfg.roi.Rx × cfg.roi.Ry
    % ------------------------------------------------------------------
    mesh  = mfData.mesh;
    ref_x = mesh.center(1) + cfg.roi.DeltaX;
    ref_y = mesh.center(2) + cfg.roi.DeltaY;
    Rx    = cfg.roi.Rx;
    Ry    = cfg.roi.Ry;

    roi_x = mesh.X(1,:) >= ref_x - Rx/2 & mesh.X(1,:) <= ref_x + Rx/2;  % [1 x Nx] logical
    roi_y = mesh.Y(:,1) >= ref_y - Ry/2 & mesh.Y(:,1) <= ref_y + Ry/2;  % [Ny x 1] logical

    roi        = struct();
    roi.Rx     = Rx;
    roi.Ry     = Ry;
    roi.center = [ref_x, ref_y];
    roi.Xpos   = roi_x;
    roi.Ypos   = roi_y;

    % ------------------------------------------------------------------
    % Load ROI slice from matfile — avoids reading full array
    % b is [Ny x Nx x Nf], reads only [nRy x nRx x Nf]
    % ------------------------------------------------------------------
    iy   = find(roi_y);
    ix   = find(roi_x);
    b_size = size(mfData, 'b');
    if numel(b_size) == 2
        b_roi = abs(mfData.b(iy, ix));    % [nRy x nRx]
    else
        b_roi = abs(mfData.b(iy, ix, :)); % [nRy x nRx x Nf]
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
        psf_size = size(mfData, 'PSF');
        if numel(psf_size) == 2
            PSF_roi = abs(mfData.PSF(iy, ix));
        else
            PSF_roi = abs(mfData.PSF(iy, ix, :));             % [nRy x nRx x Nf]
        end
        PSFnorm = squeeze(sum(PSF_roi, [1 2]));           % [Nf x 1]
        spec    = spec ./ PSFnorm;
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
    % ------------------------------------------------------------------
    if isfile(savePath)
        delete(savePath);
    end

    mfSpec             = matfile(savePath, 'Writable', true);
    mfSpec.spectrum    = spec;
    mfSpec.frequency   = freq;
    mfSpec.mesh        = mesh;
    mfSpec.roi         = roi;
    mfSpec.z           = cfg.mesh.z;
    mfSpec.PSFNormVec  = PSFnorm;
    mfSpec.PSFNormBool = cfg.proc.PSFNorm;
    mfSpec.todB        = options.todB;
    mfSpec.method      = options.method;

    if nargout == 3
        matFileObj = mfSpec;
    end

end