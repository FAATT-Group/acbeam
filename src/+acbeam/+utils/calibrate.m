function [cal_table, calibration] = calibrate(source_path, opts)
% ACBEAM.UTILS.CALIBRATE  Computes microphone array calibration factors.
%
% USAGE
%   cal_table = acbeam.utils.calibrate(source_path)
%   [cal_table, calibration] = acbeam.utils.calibrate(source_path, Name=Value)
%
% DESCRIPTION
%   Calculates acoustic calibration factors (sensitivity in Pa/mV or engineering
%   units) for microphone arrays from calibration recordings (typically a 1 kHz
%   calibrator tone). Supports data from:
%     - 'SCADAS-III': Universal File Format (.unv) datasets via acbeam.utils.readuff.
%     - 'SIEMENS-V24-II': Directory containing 'run*.mat' files.
%     - 'auto': Automatically infers the acquisition system from source_path.
%
%   For each measurement channel/run, the time signal is windowed with a
%   Hanning window, transformed to the frequency domain via FFT, and integrated
%   across the calibrator frequency band [cal_freq - bw/2, cal_freq + bw/2]:
%     cal = (sum(abs(fmic(f1:f2))) * sqrt(2)/2) * gain
%
%   Computes repeat measurements per microphone (e.g. 3 runs) and evaluates
%   the mean calibration factor.
%
% INPUT
%   source_path        (1,1) string   Path to .unv file or directory with .mat files
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   system             (1,1) string   'auto', 'SCADAS-III', or 'SIEMENS-V24-II' (default: 'auto')
%   num_mics           double         Number of microphones (default: [] -> auto-detected)
%   measure_per_mic    (1,1) double   Number of repetitions per microphone (default: 3)
%   cal_freq           (1,1) double   Center frequency of acoustic calibrator [Hz] (default: 1000)
%   freq_bandwidth     (1,1) double   Integration bandwidth around cal_freq [Hz] (default: 30)
%   gain               (1,1) double   Constant gain multiplier (default: 1.0)
%   mic_indices        double         Custom array of mic ID numbers (e.g. [1:5, 17:35] or 1:35)
%   save_xlsx          (1,1) logical  Export formatted .xlsx table with comma decimals (default: false)
%   save_mat           (1,1) logical  Save calibration matrix to .mat file (default: false)
%   output_dir         string         Destination directory for export (default: folder of source_path)
%   output_prefix      string         Custom filename prefix (default: '')
%
% OUTPUT
%   cal_table          table          MATLAB table with columns ["Cal 1", "Cal 2", ..., "Media"]
%   calibration        double         Numerical matrix of dimensions [num_mics x (measure_per_mic + 1)]
%
% EXAMPLE
%   % 1. Calibrate from SCADAS-III .unv file:
%   [tbl, cal] = acbeam.utils.calibrate('E:/data/cal_11_08_2026.unv', num_mics=35);
%
%   % 2. Calibrate from Siemens directory and save Excel:
%   tbl = acbeam.utils.calibrate('E:/data/siemens_runs/', save_xlsx=true);
%
% SEE ALSO
%   acbeam.utils.readuff, acbeam.csm.build

    arguments (Input)
        source_path        (1,1) string
        opts.system        (1,1) string {mustBeMember(opts.system, ["auto", "SCADAS-III", "SIEMENS-V24-II"])} = "auto"
        opts.num_mics      double = []
        opts.measure_per_mic (1,1) double {mustBePositive, mustBeInteger} = 3
        opts.cal_freq      (1,1) double {mustBePositive} = 1000
        opts.freq_bandwidth (1,1) double {mustBePositive} = 30
        opts.gain          (1,1) double {mustBePositive} = 1.0
        opts.mic_indices   double = []
        opts.save_xlsx     (1,1) logical = false
        opts.save_mat      (1,1) logical = false
        opts.output_dir    string = ""
        opts.output_prefix string = ""
    end

    % ------------------------------------------------------------------
    % 1. Auto-detect system and validate path
    % ------------------------------------------------------------------
    acqSystem = opts.system;
    if acqSystem == "auto"
        if isfile(source_path) && endsWith(lower(source_path), ".unv")
            acqSystem = "SCADAS-III";
        elseif isfolder(source_path)
            acqSystem = "SIEMENS-V24-II";
        else
            error("acbeam:utils:calibrate:invalidSource", ...
                "Could not automatically detect acquisition system for: %s. Specify 'system' option.", source_path);
        end
    end

    % ------------------------------------------------------------------
    % 2. Ingest acquisition data
    % ------------------------------------------------------------------
    measurePerMic = opts.measure_per_mic;

    switch acqSystem
        case "SCADAS-III"
            if ~isfile(source_path)
                error("acbeam:utils:calibrate:fileNotFound", "UNV file not found: %s", source_path);
            end
            [dirPath, fileName, fileExt] = fileparts(source_path);
            fullFile = strcat(fileName, fileExt);

            % Read dataset 58 (time/frequency measurement data)
            dataFull = acbeam.utils.readuff(char(source_path), [], 58, 0);
            if isempty(dataFull)
                error("acbeam:utils:calibrate:emptyData", "No dataset 58 records found in UNV file: %s", source_path);
            end

            % Extract Run numbers from ID_4 metadata (e.g. 'Run 1', 'Run 2', ...)
            pattern = 'Run (\d+)';
            runNumber = zeros(1, numel(dataFull));
            for k = 1:numel(dataFull)
                idStr = dataFull{k}.ID_4;
                tok = regexp(idStr, pattern, 'tokens');
                if ~isempty(tok)
                    runNumber(k) = str2double(tok{1}{1});
                else
                    runNumber(k) = k; % fallback sequential index
                end
            end

            availableRuns = unique(runNumber(runNumber > 0));
            totalRuns = numel(availableRuns);

            if isempty(opts.num_mics)
                numMics = floor(totalRuns / measurePerMic);
                if numMics == 0, numMics = 1; end
            else
                numMics = opts.num_mics;
            end
            numMeasures = numMics * measurePerMic;

        case "SIEMENS-V24-II"
            if ~isfolder(source_path)
                error("acbeam:utils:calibrate:folderNotFound", "Directory not found: %s", source_path);
            end
            dirPath = source_path;
            fullFile = "siemens_calibration";

            % Count available run*.mat files
            matFiles = dir(fullfile(dirPath, "run*.mat"));
            if isempty(matFiles)
                error("acbeam:utils:calibrate:noRunsFound", "No 'run*.mat' files found in %s", dirPath);
            end

            if isempty(opts.num_mics)
                numMics = floor(numel(matFiles) / measurePerMic);
                if numMics == 0, numMics = 1; end
            else
                numMics = opts.num_mics;
            end
            numMeasures = numMics * measurePerMic;
    end

    % ------------------------------------------------------------------
    % 3. Calculate calibration factor for each measurement run
    % ------------------------------------------------------------------
    raw_cal = zeros(numMics, measurePerMic);
    f_low = opts.cal_freq - opts.freq_bandwidth / 2;
    f_high = opts.cal_freq + opts.freq_bandwidth / 2;

    for j = 1:numMeasures
        % Determine microphone and repetition index (1-indexed)
        micIdx = ceil(j / measurePerMic);
        repIdx = mod(j - 1, measurePerMic) + 1;

        if micIdx > numMics
            break;
        end

        switch acqSystem
            case "SCADAS-III"
                pos = find(runNumber == j, 1);
                if isempty(pos)
                    warning("acbeam:utils:calibrate:missingRun", "Run %d not found in UNV dataset. Skipping.", j);
                    continue;
                end
                micSignal = double(dataFull{pos}.measData(:));
                dt = dataFull{pos}.dx;

            case "SIEMENS-V24-II"
                runNumStr = sprintf('%.3d', j - 1);
                runFile = fullfile(dirPath, sprintf("run%s.mat", runNumStr));
                if ~isfile(runFile)
                    % fallback to 1-based naming
                    runNumStr2 = sprintf('%.3d', j);
                    runFile2 = fullfile(dirPath, sprintf("run%s.mat", runNumStr2));
                    if isfile(runFile2)
                        runFile = runFile2;
                    else
                        warning("acbeam:utils:calibrate:missingMatFile", "File %s not found. Skipping.", runFile);
                        continue;
                    end
                end
                dataMat = load(runFile);
                if isfield(dataMat, 'Signal')
                    micSignal = double(dataMat.Signal.y_values.values(:));
                    dt = dataMat.Signal.x_values.increment;
                else
                    error("acbeam:utils:calibrate:invalidMat", "Struct 'Signal' not found in %s", runFile);
                end
        end

        totalSamples = length(micSignal);
        fs = 1 / dt;
        acqTime = totalSamples / fs;
        freqVec = (0:(totalSamples - 1)) / acqTime;

        % Frequency index range for calibration tone (e.g. 985 to 1015 Hz)
        [~, f1] = min(abs(freqVec - f_low));
        [~, f2] = min(abs(freqVec - f_high));

        % Hanning window with amplitude correction (factor of 2)
        win = hanning(totalSamples);
        micWindowed = micSignal .* win * 2;
        fmic = fft(micWindowed) / totalSamples;

        % Integrate amplitude around calibrator tone and convert to RMS
        calVal = (sum(abs(fmic(f1:f2))) * (sqrt(2) / 2)) * opts.gain;
        raw_cal(micIdx, repIdx) = calVal;
    end

    % ------------------------------------------------------------------
    % 4. Compute mean calibration factor per microphone
    % ------------------------------------------------------------------
    mean_cal = mean(raw_cal, 2);
    calibration = [raw_cal, mean_cal];

    % ------------------------------------------------------------------
    % 5. Build output Table
    % ------------------------------------------------------------------
    if ~isempty(opts.mic_indices)
        rowIndices = opts.mic_indices;
    elseif numMics == 24
        rowIndices = [1:5, 17:35];
    else
        rowIndices = 1:numMics;
    end

    rowNames = strings(numMics, 1);
    for m = 1:numMics
        if m <= numel(rowIndices)
            rowNames(m) = sprintf("Mic%d", rowIndices(m));
        else
            rowNames(m) = sprintf("Mic%d", m);
        end
    end

    varNames = strings(1, measurePerMic + 1);
    for r = 1:measurePerMic
        varNames(r) = sprintf("Cal_%d", r);
    end
    varNames(end) = "Media";

    cal_table = array2table(calibration, "RowNames", rowNames, "VariableNames", varNames);

    % ------------------------------------------------------------------
    % 6. Optional file exports (.xlsx with comma decimal & .mat)
    % ------------------------------------------------------------------
    outDir = opts.output_dir;
    if outDir == ""
        outDir = dirPath;
    end
    if ~isfolder(outDir)
        mkdir(outDir);
    end

    prefix = opts.output_prefix;
    if prefix == ""
        prefix = sprintf("calibration_%s", erase(fullFile, ".unv"));
    end

    if opts.save_xlsx
        xlsxPath = fullfile(outDir, sprintf("%s.xlsx", prefix));
        % Format table with comma decimals for Siemens compatibility
        calCell = num2cell(calibration);
        calCellFormatted = cellfun(@(x) strrep(sprintf('%.4f', x), '.', ','), calCell, 'UniformOutput', false);
        exportTbl = cell2table(calCellFormatted, 'RowNames', rowNames, 'VariableNames', cellstr(varNames));
        writetable(exportTbl, xlsxPath, 'WriteRowNames', true);
        fprintf("  Calibration table saved: %s\n", xlsxPath);
    end

    if opts.save_mat
        matPath = fullfile(outDir, sprintf("%s.mat", prefix));
        save(matPath, 'calibration', 'cal_table');
        fprintf("  Calibration data saved: %s\n", matPath);
    end
end
