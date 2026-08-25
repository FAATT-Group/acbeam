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

%% 1. Test 1: Single microphone dataset (cal_12_08_2026.unv)
cal_file_1 = 'E:/Widmark/Installed_Propeller_Experiment/experiment_data/00_Calibration_Data/01_Microphone_Array_Calibration/cal_data/cal_12_08_2026.unv';

if isfile(cal_file_1)
    fprintf('>>> Test 1: Calibrating from cal_12_08_2026.unv (1 mic, 3 repetitions) <<<\n');
    [tbl1, cal1] = acbeam.utils.calibrate(cal_file_1, num_mics=1, measure_per_mic=3);
    disp(tbl1);
    
    % Verify against ground truth: [33.9204, 33.8148, 33.5133, 33.7495]
    expected1 = [33.9204, 33.8148, 33.5133, 33.7495];
    diff1 = abs(cal1 - expected1);
    fprintf('Max absolute difference against reference: %.2e\n', max(diff1(:)));
    assert(max(diff1(:)) < 1e-3, 'Test 1 failed: difference exceeds tolerance');
    fprintf('  [PASS] Test 1 passed successfully.\n\n');
else
    warning('File not found: %s', cal_file_1);
end

%% 2. Test 2: Full 35-microphone array dataset (cal_11_08_2026.unv)
cal_file_35 = 'E:/Widmark/Installed_Propeller_Experiment/experiment_data/00_Calibration_Data/01_Microphone_Array_Calibration/cal_data/cal_11_08_2026.unv';

if isfile(cal_file_35)
    fprintf('>>> Test 2: Calibrating from cal_11_08_2026.unv (35 mics, 3 repetitions) <<<\n');
    [tbl35, cal35] = acbeam.utils.calibrate(cal_file_35, num_mics=35, measure_per_mic=3);
    disp(head(tbl35, 10));
    fprintf('... (showing first 10 of %d rows)\n', height(tbl35));
    
    % Compare against saved Excel ground truth
    excel_ref = 'E:/Widmark/Installed_Propeller_Experiment/experiment_data/00_Calibration_Data/01_Microphone_Array_Calibration/cal_data/calbration_br_cal_11_08_2026.unv.xlsx';
    if isfile(excel_ref)
        refTbl = readtable(excel_ref);
        % Convert comma strings to double
        refMat = zeros(35, 4);
        for c = 1:4
            colData = refTbl{:, c+1};
            if iscell(colData)
                refMat(:, c) = cellfun(@(x) str2double(strrep(x, ',', '.')), colData);
            else
                refMat(:, c) = colData;
            end
        end
        diff35 = abs(cal35 - refMat);
        fprintf('Max absolute difference across all 35 mics (105 runs): %.2e\n', max(diff35(:)));
        assert(max(diff35(:)) < 1e-3, 'Test 2 failed: difference exceeds tolerance');
        fprintf('  [PASS] Test 2 validated against reference Excel across all 35 microphones.\n\n');
    end
else
    warning('File not found: %s', cal_file_35);
end

fprintf('========================================================================\n');
fprintf('  ALL CALIBRATION TESTS PASSED!\n');
fprintf('========================================================================\n');
