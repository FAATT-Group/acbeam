%% ACBEAM — Library Installation Script
%
% Run this script ONCE after cloning the repository to register the
% library on the MATLAB path. After running, MATLAB remembers the path
% across sessions — no need to run again unless MATLAB is reinstalled.
%
% USAGE
%   >> cd C:\libs\acbeam        % Windows
%   >> cd ~/libs/acbeam         % Linux / macOS
%   >> install
%
% After installation, the library is available from any working directory:
%   >> cfg = acbeam.config();
%
% TO UPDATE
%   Pull the latest changes and clear the function cache:
%   >> cd C:\libs\acbeam        % Windows (or cd ~/libs/acbeam on Linux/macOS)
%   (run git pull in your terminal)
%   >> clear functions
%   >> rehash

% -------------------------------------------------------------------------

root = fileparts(mfilename('fullpath'));
src  = fullfile(root, 'src');

% Installations before v1.0.0 registered the repository root (where +acbeam
% used to live). Remove it so that only the src folder is on the path.
if contains([pathsep, path, pathsep], [pathsep, root, pathsep])
    rmpath(root);
end

% Add only the src folder — MATLAB resolves the +acbeam package automatically
addpath(src);
status = savepath();

% If default savepath failed (common on Linux/macOS due to root permissions on matlabroot,
% or on Windows without admin privileges), attempt to save to the user's personal path
saved_to_userpath = false;
saved_path_file = '';
if status ~= 0
    user_dir = '';

    % 1. Try MATLAB userpath if defined and valid
    up = userpath;
    if ~isempty(up)
        if contains(up, pathsep)
            up_parts = strsplit(up, pathsep);
            up = up_parts{1};
        end
        if exist(up, 'dir')
            user_dir = up;
        end
    end

    % 2. Fallback to standard platform user folders
    if isempty(user_dir)
        home_dir = getenv('HOME');
        if isempty(home_dir)
            try
                home_dir = char(java.lang.System.getProperty('user.home'));
            catch
                home_dir = getenv('USERPROFILE');
            end
        end

        if ~isempty(home_dir)
            if isunix || ismac
                user_dir = fullfile(home_dir, 'matlab');
            else
                user_dir = fullfile(home_dir, 'Documents', 'MATLAB');
            end
        end
    end

    % 3. Attempt to create user directory and save pathdef.m
    if ~isempty(user_dir)
        if ~exist(user_dir, 'dir')
            [~, ~] = mkdir(user_dir);
        end
        user_pathdef = fullfile(user_dir, 'pathdef.m');
        status = savepath(user_pathdef);
        if status == 0
            saved_to_userpath = true;
            saved_path_file = user_pathdef;
        end
    end
end

% -------------------------------------------------------------------------

fprintf('\n');
fprintf('  ╔══════════════════════════════════════════╗\n');
fprintf('  ║           acbeam  |  installed           ║\n');
fprintf('  ╚══════════════════════════════════════════╝\n');
fprintf('\n');

if status == 0
    if saved_to_userpath
        fprintf('  Path saved successfully to user path (%s).\n', saved_path_file);
    else
        fprintf('  Path saved successfully.\n');
    end
else
    fprintf('  Warning: could not save path (savepath returned %d).\n', status);
    if isunix || ismac
        fprintf('  On Linux/macOS, create ~/matlab and run: savepath(''~/matlab/pathdef.m'')\n');
    else
        fprintf('  On Windows, run MATLAB as administrator or run: savepath(fullfile(userpath, ''pathdef.m''))\n');
    end
end

fprintf('  Root : %s\n', root);
fprintf('\n');
fprintf('  Quick test:\n');
fprintf('    >> cfg = acbeam.config();\n');
fprintf('    >> acbeam.config.print(cfg)\n');
fprintf('\n');