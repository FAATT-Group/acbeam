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

% -------------------------------------------------------------------------

fprintf('\n');
fprintf('  ╔══════════════════════════════════════════╗\n');
fprintf('  ║           acbeam  |  installed           ║\n');
fprintf('  ╚══════════════════════════════════════════╝\n');
fprintf('\n');

if status == 0
    fprintf('  Path saved successfully.\n');
else
    fprintf('  Warning: could not save path (savepath returned %d).\n', status);
    fprintf('  You may need to run install again next session.\n');
end

fprintf('  Root : %s\n', root);
fprintf('\n');
fprintf('  Quick test:\n');
fprintf('    >> cfg = acbeam.config();\n');
fprintf('    >> acbeam.config.print(cfg)\n');
fprintf('\n');