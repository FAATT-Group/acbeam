function [nameFile, fullPath] = filename(cfg, name, method, options)
% ACBEAM.UTILS.FILENAME  Resolves standard output filenames for beamforming algorithms.
%
% USAGE
%   nameFile             = acbeam.utils.filename(cfg, name)
%   nameFile             = acbeam.utils.filename(cfg, name, method)
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, dirpath=dirpath)
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, style="compact")
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, prefix="Spec_")
%
% DESCRIPTION
%   Builds the canonical filename for beamforming output files (e.g. CBF,
%   DBF, CLEAN, DAMAS) based on processing parameters in cfg and run name.
%   Used across acbeam algorithms and results to ensure consistent file naming.
%
%   Supports three naming conventions configured via cfg.proc.namingStyle:
%     - 'compact' (default): Short tokens without redundant characters to
%                           guarantee paths stay safely under the Windows
%                           MAX_PATH (260 character) limit:
%                           <run_dir>/<run_name>/<METHOD>/<METHOD>_51k_ov75_L1.500_0.475_d0.040_0.040_C0.00_0.00_z0.495.mat
%     - 'clean'            : Verbose descriptive parameters without run name:
%                           <run_dir>/<run_name>/<METHOD>/<METHOD>_51200Hz_Overlap_0.75_Lxy_..._z_0.495m.mat
%     - 'legacy'           : Verbose descriptive parameters with run name appended:
%                           <run_dir>/<run_name>/<METHOD>/<METHOD>_51200Hz_Overlap_..._<run_name>.mat
%
%   When dirpath is provided and checkExist=true (default), the function
%   intelligently checks disk: if the requested style file is not found on
%   disk but an older style file exists (compact, clean, or legacy), it
%   automatically resolves to the existing file for seamless backward compatibility.
%
% INPUT
%   cfg     (1,1) acbeam.config   configuration object
%   name    (1,1) string          run name (from fileparts of run_file)
%   method  (1,1) string          beamforming method label (default: "CBF")
%                                   e.g. "CBF", "DBF", "CLEAN", "DAMAS"
%
% OPTIONS (name-value)
%   dirpath     (1,1) string   directory path where file is stored (default: "")
%   style       (1,1) string   naming style override ("compact", "clean", or "legacy", default: "")
%   prefix      (1,1) string   prefix string prepended to filename (default: "")
%   checkExist  (1,1) logical  check disk and fallback to alternative style if found (default: true)
%   includeROI  logical        include ROI tokens in filename (default: auto, true for spectrum)
%   tag         (1,1) string   custom identifier tag appended to filename (default: "")
%
% OUTPUT
%   nameFile  (1,1) string   filename with .mat extension
%   fullPath  (1,1) string   full file path (fullfile(dirpath, nameFile))
%
% EXAMPLE
%   [~, name, ~] = fileparts('data/run01.mat');
%   nameFile = acbeam.utils.filename(cfg, name, 'CBF');
%   % -> 'CBF_51k_ov75_L1.500_0.475_d0.040_0.040_C0.00_0.00_z0.495.mat'
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.results.map, acbeam.results.spectrum

    arguments (Input)
        cfg                (1,1) acbeam.config
        name               (1,1) string  = ""
        method             (1,1) string  = "CBF"
        options.dirpath    (1,1) string  = ""
        options.style      (1,1) string  = ""
        options.prefix     (1,1) string  = ""
        options.checkExist (1,1) logical = true
        options.includeROI = []
        options.tag        (1,1) string  = ""
    end

    arguments (Output)
        nameFile (1,1) string
        fullPath (1,1) string
    end

    % ------------------------------------------------------------------
    % 0. Resolve ROI and Tag options
    % ------------------------------------------------------------------
    prefixIn = string(options.prefix);
    if isempty(options.includeROI)
        includeROI = startsWith(prefixIn, ["Spec", "Spectrum"]);
    else
        includeROI = logical(options.includeROI);
    end

    tagStr = "";
    if options.tag ~= ""
        tagStr = strtrim(options.tag);
    elseif isfield(cfg.roi, 'tag') && string(cfg.roi.tag) ~= ""
        tagStr = strtrim(string(cfg.roi.tag));
    elseif isfield(cfg.roi, 'name') && string(cfg.roi.name) ~= ""
        tagStr = strtrim(string(cfg.roi.name));
    end
    if tagStr ~= ""
        tagStr = regexprep(tagStr, '[^\w\-]', '_');
    end

    % ------------------------------------------------------------------
    % 1. Build compact stem (short, concise, safe for MAX_PATH)
    % ------------------------------------------------------------------
    fs_val = cfg.freq.SampleRate;
    if mod(fs_val, 1000) == 0
        fs_str = sprintf('%dk', round(fs_val / 1000));
    elseif abs(fs_val - round(fs_val/1000)*1000) < 500
        fs_str = sprintf('%dk', round(fs_val / 1000));
    else
        fs_str = sprintf('%.1fk', fs_val / 1000);
    end

    ov_str = sprintf('ov%.0f', cfg.freq.BlockOverlap * 100);
    L_str  = sprintf('L%.3f_%.3f', cfg.mesh.Lx, cfg.mesh.Ly);
    d_str  = sprintf('d%.3f_%.3f', cfg.mesh.gridx, cfg.mesh.gridy);
    C_str  = sprintf('C%.2f_%.2f', cfg.mesh.Cx, cfg.mesh.Cy);
    z_str  = sprintf('z%.3f', cfg.mesh.z);

    baseCompactStem = sprintf('%s_%s_%s_%s_%s_%s_%s', ...
        method, fs_str, ov_str, L_str, d_str, C_str, z_str);

    % ------------------------------------------------------------------
    % 2. Build verbose stem (legacy descriptive format)
    % ------------------------------------------------------------------
    baseVerboseStem = sprintf(['%s_%dHz_Overlap_%.2f_' ...
                           'Lxy_%.3f_%.3fm_dxy_%.3f_%.3fm_' ...
                           'Cxy_%.3f_%.3f_z_%.3fm'], ...
                           method, ...
                           round(cfg.freq.SampleRate), ...
                           cfg.freq.BlockOverlap, ...
                           cfg.mesh.Lx,   cfg.mesh.Ly, ...
                           cfg.mesh.gridx, cfg.mesh.gridy, ...
                           cfg.mesh.Cx,   cfg.mesh.Cy, ...
                           cfg.mesh.z);

    if includeROI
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

        R_str = sprintf('R%.3f_%.3f', cfg.roi.Rx, cfg.roi.Ry);
        if abs(round(dx * 100) - dx * 100) < 1e-4 && abs(round(dy * 100) - dy * 100) < 1e-4
            dC_str = sprintf('dC%.2f_%.2f', dx, dy);
        else
            dC_str = sprintf('dC%.3f_%.3f', dx, dy);
        end

        if tagStr ~= ""
            compactStem = sprintf('%s_%s_%s_%s', baseCompactStem, tagStr, R_str, dC_str);
            verboseStem = sprintf('%s_%s_Rxy_%.3f_%.3fm_dCxy_%.3f_%.3fm', ...
                baseVerboseStem, tagStr, cfg.roi.Rx, cfg.roi.Ry, dx, dy);
        else
            compactStem = sprintf('%s_%s_%s', baseCompactStem, R_str, dC_str);
            verboseStem = sprintf('%s_Rxy_%.3f_%.3fm_dCxy_%.3f_%.3fm', ...
                baseVerboseStem, cfg.roi.Rx, cfg.roi.Ry, dx, dy);
        end
    else
        compactStem = baseCompactStem;
        verboseStem = baseVerboseStem;
    end

    % ------------------------------------------------------------------
    % 3. Prefix resolution for compact vs verbose
    % ------------------------------------------------------------------
    if prefixIn == "Spectrum_"
        prefixCompact = "Spec_";
        prefixVerbose = "Spectrum_";
    elseif prefixIn == "Spec_"
        prefixCompact = "Spec_";
        prefixVerbose = "Spectrum_";
    else
        prefixCompact = prefixIn;
        prefixVerbose = prefixIn;
    end

    compactFile = prefixCompact + string(compactStem) + ".mat";
    cleanFile   = prefixVerbose + string(verboseStem) + ".mat";

    cleanName = strtrim(name);
    if cleanName ~= ""
        legacyFile = prefixVerbose + string(verboseStem) + "_" + cleanName + ".mat";
    else
        legacyFile = cleanFile;
    end

    % ------------------------------------------------------------------
    % 4. Determine preferred naming style
    % ------------------------------------------------------------------
    style = lower(strtrim(options.style));
    if style == ""
        if isfield(cfg.proc, 'namingStyle')
            style = lower(string(cfg.proc.namingStyle));
        else
            style = "compact";
        end
    end

    switch style
        case "compact"
            primaryFile = compactFile;
            fallbackCandidates = [cleanFile, legacyFile, ...
                prefixVerbose + string(compactStem) + ".mat", ...
                prefixCompact + string(verboseStem) + ".mat"];
        case "clean"
            primaryFile = cleanFile;
            fallbackCandidates = [compactFile, legacyFile];
        case "legacy"
            primaryFile = legacyFile;
            fallbackCandidates = [compactFile, cleanFile];
        otherwise
            error('acbeam:utils:filename:invalidStyle', ...
                'Invalid naming style: "%s". Must be "compact", "clean" or "legacy".', style);
    end

    % ------------------------------------------------------------------
    % 5. Intelligent fallback if dirpath is provided
    % ------------------------------------------------------------------
    nameFile = primaryFile;
    if options.dirpath ~= "" && options.checkExist
        primaryPath = fullfile(options.dirpath, primaryFile);
        if ~isfile(primaryPath)
            for cand = fallbackCandidates
                candPath = fullfile(options.dirpath, cand);
                if isfile(candPath)
                    nameFile = cand;
                    break;
                end
            end
        end
    end

    if options.dirpath ~= ""
        fullPath = fullfile(options.dirpath, nameFile);
    else
        fullPath = nameFile;
    end

    % Warning for Windows MAX_PATH limit (260 characters)
    if ispc && options.dirpath ~= "" && strlength(fullPath) >= 260
        warning('acbeam:utils:filename:pathTooLong', ...
            ['[acbeam.utils.filename] Resolved path length is %d characters (>= 260 limit on Windows):\n' ...
             '  %s\n' ...
             'Writing to this path may fail due to Windows MAX_PATH limitation.'], ...
            strlength(fullPath), fullPath);
    end

end