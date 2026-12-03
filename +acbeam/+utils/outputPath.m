function [savePath, nameFile, dirpath] = outputPath(run_file, method, cfg, options)
% ACBEAM.UTILS.OUTPUTPATH  Resolves (and creates) the output folder and file of a method.
%
% USAGE
%   savePath = acbeam.utils.outputPath(run_file, "CBF", cfg)
%   [savePath, nameFile, dirpath] = acbeam.utils.outputPath(run_file, "DBF", cfg, dirpath=d)
%
% DESCRIPTION
%   Default location is <run_dir>/<run_name>/<METHOD>/ (or <pwd>/<run_name>/<METHOD>/
%   when run_file has no folder). The file name follows acbeam.utils.filename,
%   including its fallback to existing files written with older naming styles.
%
% INPUT
%   run_file  (1,1) string        path/identifier of the run
%   method    (1,1) string        method label, e.g. "CBF", "DBF"
%   cfg       (1,1) acbeam.config configuration object
%
% OPTIONS (name-value)
%   dirpath   (1,1) string        output folder override (default: "")
%
% OUTPUT
%   savePath  (1,1) string        full path of the output .mat file
%   nameFile  (1,1) string        file name
%   dirpath   (1,1) string        output folder (created if missing)
%
% SEE ALSO
%   acbeam.utils.filename, acbeam.io.Checkpoint

    arguments
        run_file (1,1) string
        method   (1,1) string
        cfg      (1,1) acbeam.config
        options.dirpath (1,1) string = ""
    end

    [filepath, name, ~] = fileparts(run_file);
    if options.dirpath ~= ""
        dirpath = options.dirpath;
    elseif filepath == ""
        dirpath = string(fullfile(pwd, name, method));
    else
        dirpath = string(fullfile(filepath, name, method));
    end
    [~, ~, ~] = mkdir(dirpath);

    [nameFile, savePath] = acbeam.utils.filename(cfg, name, char(method), dirpath=dirpath);
end
