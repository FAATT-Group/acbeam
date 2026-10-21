%% ACBEAM — Library Installation Script
%
% Run this script ONCE after cloning the repository to register the
% library on the MATLAB path. After running, MATLAB remembers the path
% across sessions — no need to run again unless MATLAB is reinstalled.
%
% USAGE
%   >> cd C:\libs\acbeam
%   >> install
%
% After installation, the library is available from any working directory:
%   >> cfg = acbeam.config();
%
% TO UPDATE
%   Pull the latest changes and clear the function cache:
%   >> cd C:\libs\acbeam
%   (run git pull in your terminal)
%   >> clear functions
%   >> rehash

% -------------------------------------------------------------------------

root = fileparts(mfilename('fullpath'));

% Add only the repository root — MATLAB resolves +acbeam automatically
addpath(root);
status = savepath();

% If default savepath failed (common on Linux/macOS due to root permissions on matlabroot),
% attempt to save to the user's personal ~/matlab/pathdef.m
saved_to_userpath = false;
if status ~= 0 && (isunix || ismac)
    user_matlab = fullfile(getenv('HOME'), 'matlab');
    if ~exist(user_matlab, 'dir')
        [~, ~] = mkdir(user_matlab);
    end
    user_pathdef = fullfile(user_matlab, 'pathdef.m');
    status = savepath(user_pathdef);
    if status == 0
        saved_to_userpath = true;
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
        fprintf('  Path saved successfully to user path (~/matlab/pathdef.m).\n');
    else
        fprintf('  Path saved successfully.\n');
    end
else
    fprintf('  Warning: could not save path (savepath returned %d).\n', status);
    fprintf('  On Linux/macOS, create ~/matlab and run: savepath(''~/matlab/pathdef.m'')\n');
end

fprintf('  Root : %s\n', root);
fprintf('\n');
fprintf('  Quick test:\n');
fprintf('    >> cfg = acbeam.config();\n');
fprintf('    >> acbeam.config.print(cfg)\n');
fprintf('\n');