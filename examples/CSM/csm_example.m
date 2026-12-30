%% Example: Fast Hermitian CSM Calculation and Loading
% This script demonstrates how to compute the Cross-Spectral Matrix (CSM)
% using both the direct time-series matrix input (generic DAQ) and
% the SCADAS file ingestion utility.

clc
clear all
close all

%% 1. Create Configuration
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
cleanup_outputs = true; % Set to false to keep generated files in _example_output/

cfg = acbeam.config();
cfg.physics.U = 9;
cfg.physics.Mach = cfg.physics.U / cfg.physics.c;

cfg.freq.fRange = [0, 10000];
cfg.mesh.z = 0.645;
cfg.compute.use_gpu = true; % Use GPU if available
acbeam.config.print(cfg);

%% 2. Option A: Ingest SCADAS data with acbeam.utils.read_scadas & Build with raw matrix
% Optional path to an external SCADAS measurement file:
file = fullfile(this_dir, 'data', 'run01.mat');
work_dir = fullfile(this_dir, '_example_output');
using_external = isfile(file);

if using_external
    % Read SCADAS file into raw time series matrix [Nsamples x M]
    [raw_data, fs, ch_names] = acbeam.utils.read_scadas(file);
    fprintf('Loaded %d channels, %d samples, fs = %.0f Hz\n', ...
            size(raw_data, 2), size(raw_data, 1), fs);
    cfg.freq.SampleRate = fs;

    % Build CSM using direct numeric matrix input (generalized for any DAQ)
    fprintf('\n--- Computing CSM with direct matrix input ---\n');
    acbeam.csm.build(file, raw_data, cfg);
else
    % Synthetic fallback demo stored inside this example folder
    fprintf('\nExternal file not found. Generating synthetic signal for demonstration...\n');
    fs = cfg.freq.SampleRate;
    raw_data = randn(round(fs * 2), 24); % 24 mics, 2 seconds
    if ~isfolder(work_dir), mkdir(work_dir); end
    file = fullfile(work_dir, 'synthetic_run.mat');
    acbeam.csm.build(file, raw_data, cfg);
end

%% 3. Option B: Alternative one-step SCADAS build
% If using SCADAS files directly, you can also simply call:
% acbeam.csm.build(file, cfg);

%% 4. Load Single Frequency Slice of CSM
k = 100;
f = cfg.freqResolution * k;
fprintf('\nLoading CSM slice at index k = %d (f = %.2f Hz)...\n', k, f);

CSM = acbeam.csm.load(file, cfg, k=int16(k));
CSM = acbeam.utils.to_device(CSM, cfg);

[x, y] = size(CSM);
[X, Y] = meshgrid(1:x, 1:y);

figure('Name', 'CSM Raw Slice', 'Color', 'w');
contourf(X, Y, 10 * log10(abs(CSM)));
colormap parula;
clim([-60 -35]);
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = '$10\log_{10}(|\mathrm{CSM}|)$';
c.Label.FontSize = 14;
xlabel('Microphone Index');
ylabel('Microphone Index');
set(gca, 'YDir', 'reverse');
title(sprintf('Contour Plot of CSM at %.1f Hz', f));

%% 5. Apply Diagonal Removal (Remove Incoherent Self-Noise)
CSM_no_diag = acbeam.csm.diagRemove(CSM);

figure('Name', 'CSM Diag Removed', 'Color', 'w');
contourf(X, Y, 10 * log10(abs(CSM_no_diag)));
colormap parula;
clim([-60 -35]);
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = '$10\log_{10}(|\mathrm{CSM}|)$';
c.Label.FontSize = 14;
xlabel('Microphone Index');
ylabel('Microphone Index');
set(gca, 'YDir', 'reverse');
title(sprintf('Contour Plot of CSM at %.1f Hz (Diagonal Removed)', f));

%% 6. Coherence Weighting Vector
w = acbeam.csm.coherenceWeighting(CSM);
fprintf('Coherence weighting evaluated successfully for %d microphones.\n', numel(w));

%% 7. Optional Cleanup
if cleanup_outputs && ~using_external && isfolder(work_dir)
    rmdir(work_dir, 's');
    fprintf('Cleaned up example output folder: %s\n', work_dir);
end
