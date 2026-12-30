%% ACBEAM — Microphone Array Calibration Example & Validation
%
% This script demonstrates how to compute microphone calibration factors
% (sensitivity in Pa/mV or engineering units) using the acbeam library.
%
% USAGE
%   >> run examples/calibration/calibration_example.m

clc;
clear;
close all;

fprintf('========================================================================\n');
fprintf('  ACBEAM MICROPHONE CALIBRATION TEST & VALIDATION\n');
fprintf('========================================================================\n\n');

%% 1. Single microphone dataset (example .unv file)
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end

% Replace with the path to your own Universal File Format (.unv) calibration files:
cal_file_1 = fullfile(this_dir, 'data', 'cal_1mic.unv');

if isfile(cal_file_1)
    fprintf('>>> Calibrating from %s (1 mic, 3 repetitions) <<<\n', cal_file_1);
    [tbl1, cal1] = acbeam.utils.calibrate(cal_file_1, num_mics=1, measure_per_mic=3);
    disp(tbl1);
else
    fprintf('Sample file not found (%s). Place your .unv file there to run this section.\n\n', cal_file_1);
end

%% 2. Full 35-microphone array dataset (example .unv file)
cal_file_35 = fullfile(this_dir, 'data', 'cal_35mics.unv');

if isfile(cal_file_35)
    fprintf('>>> Calibrating from %s (35 mics, 3 repetitions) <<<\n', cal_file_35);
    [tbl35, cal35] = acbeam.utils.calibrate(cal_file_35, num_mics=35, measure_per_mic=3);
    disp(head(tbl35, 10));
    fprintf('... (showing first 10 of %d rows)\n', height(tbl35));
else
    fprintf('Sample file not found (%s). Place your .unv file there to run this section.\n\n', cal_file_35);
end

fprintf('========================================================================\n');
fprintf('  CALIBRATION EXAMPLE FINISHED\n');
fprintf('========================================================================\n');
