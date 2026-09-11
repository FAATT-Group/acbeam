function [nameFile, fullPath] = filename(cfg, name, method, options)
% ACBEAM.UTILS.FILENAME  Resolves standard output filenames for beamforming algorithms.
%
% USAGE
%   nameFile             = acbeam.utils.filename(cfg, name)
%   nameFile             = acbeam.utils.filename(cfg, name, method)
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, dirpath=dirpath)
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, style="clean")
%   [nameFile, fullPath] = acbeam.utils.filename(cfg, name, method, prefix="Spectrum_")
%
% DESCRIPTION
%   Builds the canonical filename for beamforming output files (e.g. CBF,
%   DBF, CLEAN, DAMAS) based on processing parameters in cfg and run name.
%   Used across acbeam algorithms and results to ensure consistent file naming.
%
%   Supports two naming conventions configured via cfg.proc.namingStyle:
%     - 'clean'  (default): Omits run name from filename to prevent Windows
%                           MAX_PATH (260 character) limits, as the run name
%                           is already preserved in the parent folder path:
%                           <run_dir>/<run_name>/<METHOD>/<METHOD>_..._z_0.495m.mat
%     - 'legacy'          : Appends _<run_name> at the end of the filename:
%                           <run_dir>/<run_name>/<METHOD>/<METHOD>_..._z_0.495m_<run_name>.mat
%
%   When dirpath is provided and checkExist=true (default), the function
%   intelligently checks disk: if the requested style file is not found on
%   disk but the alternative style file exists, it automatically resolves to
%   the existing file for seamless backward compatibility when reading.
%
% INPUT
%   cfg     (1,1) acbeam.config   configuration object
%   name    (1,1) string          run name (from fileparts of run_file)
%   method  (1,1) string          beamforming method label (default: "CBF")
%                                   e.g. "CBF", "DBF", "CLEAN", "DAMAS"
%
% OPTIONS (name-value)
%   dirpath     (1,1) string   directory path where file is stored (default: "")
%   style       (1,1) string   naming style override ("clean" or "legacy", default: "")
%   prefix      (1,1) string   prefix string prepended to filename (default: "")
%   checkExist  (1,1) logical  check disk and fallback to alternative style if found (default: true)
%
% OUTPUT
%   nameFile  (1,1) string   filename with .mat extension
%   fullPath  (1,1) string   full file path (fullfile(dirpath, nameFile))
%
% EXAMPLE
%   [~, name, ~] = fileparts('data/run01.mat');
%   nameFile = acbeam.utils.filename(cfg, name, 'CBF');
%   % -> 'CBF_51200Hz_Overlap_0.75_Lxy_1.000_1.000m_dxy_0.040_0.040m_Cxy_0.000_0.000_z_1.000m.mat'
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
    end

    arguments (Output)
        nameFile (1,1) string
        fullPath (1,1) string
    end

    % Base stem with algorithm parameters
    baseStem = sprintf(['%s_%dHz_Overlap_%.2f_' ...
                        'Lxy_%.3f_%.3fm_dxy_%.3f_%.3fm_' ...
                        'Cxy_%.3f_%.3f_z_%.3fm'], ...
                        method, ...
                        cfg.freq.SampleRate, ...
                        cfg.freq.BlockOverlap, ...
                        cfg.mesh.Lx,   cfg.mesh.Ly, ...
                        cfg.mesh.gridx, cfg.mesh.gridy, ...
                        cfg.mesh.Cx,   cfg.mesh.Cy, ...
                        cfg.mesh.z);

    prefixStem = options.prefix + string(baseStem);

    cleanFile = prefixStem + ".mat";

    cleanName = strtrim(name);
    if cleanName ~= ""
        legacyFile = prefixStem + "_" + cleanName + ".mat";
    else
        legacyFile = cleanFile;
    end

    % Determine preferred naming style
    style = lower(strtrim(options.style));
    if style == ""
        if isfield(cfg.proc, 'namingStyle')
            style = lower(string(cfg.proc.namingStyle));
        else
            style = "clean";
        end
    end

    if style == "clean"
        primaryFile   = cleanFile;
        secondaryFile = legacyFile;
    elseif style == "legacy"
        primaryFile   = legacyFile;
        secondaryFile = cleanFile;
    else
        error('acbeam:utils:filename:invalidStyle', ...
            'Invalid naming style: "%s". Must be "clean" or "legacy".', style);
    end

    % Intelligent fallback when dirpath is provided
    nameFile = primaryFile;
    if options.dirpath ~= "" && options.checkExist
        primaryPath   = fullfile(options.dirpath, primaryFile);
        secondaryPath = fullfile(options.dirpath, secondaryFile);

        if ~isfile(primaryPath) && isfile(secondaryPath)
            nameFile = secondaryFile;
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