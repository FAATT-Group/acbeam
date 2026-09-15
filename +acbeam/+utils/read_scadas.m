function [data, fs, channel_names] = read_scadas(file_path, options)
% ACBEAM.UTILS.READ_SCADAS  Reads microphone time-series data exported from SCADAS/Siemens.
%
% USAGE
%   data = acbeam.utils.read_scadas(file_path)
%   [data, fs] = acbeam.utils.read_scadas(file_path)
%   [data, fs, channel_names] = acbeam.utils.read_scadas(file_path)
%   [data, fs, channel_names] = acbeam.utils.read_scadas(file_path, num_samples=50000)
%
% DESCRIPTION
%   Loads raw microphone data exported by SCADAS / Siemens acquisition systems
%   from a MATLAB .mat file. Each channel is typically stored as a struct
%   containing 'y_values.values' (signal amplitudes) and 'x_values.increment'
%   (time step dt).
%
%   The function extracts and organizes all channel signals into an
%   [Nsamples x M] matrix of double precision, where M is the number of
%   microphones/channels.
%
% INPUT
%   file_path     (1,1) string   Path to the SCADAS/Siemens .mat file
%
% OPTIONS (name-value)
%   num_samples   double         Maximum number of samples to read per channel
%                                (default: [] -> reads all available samples)
%
% OUTPUT
%   data          (:,:) double   Microphone time-series matrix [Nsamples x M]
%   fs            (1,1) double   Sampling frequency in Hz (calculated from dt)
%   channel_names (:,1) string   List of channel/field names identified in file
%
% EXAMPLE
%   [raw_data, fs, ch_names] = acbeam.utils.read_scadas('data/run01.mat');
%   fprintf('Loaded %d channels, fs = %.0f Hz, %d samples\n', ...
%           size(raw_data, 2), fs, size(raw_data, 1));
%
% SEE ALSO
%   acbeam.csm.build, acbeam.utils.readuff, acbeam.utils.calibrate

    arguments (Input)
        file_path           (1,1) string {mustBeFile}
        options.num_samples double = []
    end

    arguments (Output)
        data          (:,:) double
        fs            double
        channel_names (:,1) string
    end

    % ------------------------------------------------------------------
    % Load .mat file
    % ------------------------------------------------------------------
    raw_struct = load(file_path);
    names = fieldnames(raw_struct);

    if isempty(names)
        error('acbeam:utils:read_scadas:emptyFile', ...
            'File "%s" contains no variables.', file_path);
    end

    % Filter names to structures containing y_values
    valid_names = strings(0, 1);
    for k = 1:numel(names)
        fld = raw_struct.(names{k});
        if isstruct(fld) && isfield(fld, 'y_values') && isfield(fld.y_values, 'values')
            valid_names(end+1, 1) = string(names{k}); %#ok<AGROW>
        end
    end

    if isempty(valid_names)
        error('acbeam:utils:read_scadas:invalidFormat', ...
            'No SCADAS signal structs (with y_values.values) found in "%s".', file_path);
    end

    % Guarantee channels are sorted in ascending order (Signal_00 to Signal_34)
    channel_names = sort(valid_names);
    M = numel(channel_names);

    % ------------------------------------------------------------------
    % Determine total number of samples and sampling rate
    % ------------------------------------------------------------------
    first_ch = raw_struct.(char(channel_names(1)));
    total_available = numel(first_ch.y_values.values);

    if isempty(options.num_samples)
        Nsamples = total_available;
    else
        Nsamples = min(total_available, round(options.num_samples));
    end

    % Sampling frequency from x_values.increment (dt)
    if isfield(first_ch, 'x_values') && isfield(first_ch.x_values, 'increment') && first_ch.x_values.increment > 0
        fs_calc = 1.0 / double(first_ch.x_values.increment);
        if abs(fs_calc - round(fs_calc)) < 1e-3
            fs = round(fs_calc);
        else
            fs = fs_calc;
        end
    else
        fs = NaN;
    end

    % ------------------------------------------------------------------
    % Pre-allocate and extract signals into [Nsamples x M]
    % ------------------------------------------------------------------
    data = zeros(Nsamples, M);
    for i = 1:M
        ch_struct = raw_struct.(char(channel_names(i)));
        vals = double(ch_struct.y_values.values);
        data(:, i) = vals(1:Nsamples);
    end
end
