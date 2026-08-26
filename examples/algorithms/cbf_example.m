%% Example: Conventional Beamforming (CBF)
% Demonstrates Conventional Beamforming calculation with both:
% 1. Direct time-series matrix input (data=raw_data or positional)
% 2. Automated SCADAS file reading

clc
clear all
close all

%% 1. Path & Data Ingestion
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';

%% 2. Create Config Object
cfg = acbeam.config();
cfg.compute.use_gpu = true;

% Flow and Tunnel
cfg.physics.U    = 10;
cfg.physics.Mach = cfg.physics.U / cfg.physics.c;

% Frequency parameters
cfg.freq.fRange       = [0 10000];
cfg.freq.BlockOverlap = 0.75;
cfg.freq.nfft         = 16384;
cfg.freq.DataFraction = 0.51;

% Mesh
cfg.mesh.Lx = 1.0;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = 0.0;
cfg.mesh.Cy = 0.0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;
cfg.mesh.forceIncludeCenter = true;
cfg.mesh.z = 0.645;

% ROI
cfg.roi.Rx     = 0.3;
cfg.roi.Ry     = 0.8;
cfg.roi.DeltaX = 0.025;
cfg.roi.DeltaY = 0.0;

% Processing flags
cfg.proc.CSMCalculus    = 1; % 1 = compute CSM, 0 = load precomputed
cfg.proc.CW             = 0;
cfg.proc.HardWall       = 1;
cfg.proc.DiagonalRemove = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

%% 3. Generate Scan Mesh
mesh = acbeam.mesh.build(cfg);

%% 4. Load Array Coordinates
array_file = fullfile(fileparts(mfilename('fullpath')), 'array24mics.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);

%% 5. Run Conventional Beamforming (CBF)
if isfile(run_file)
    % Option A: Read time series with read_scadas and pass data directly
    [raw_data, fs] = acbeam.utils.read_scadas(run_file);
    fprintf('Running CBF with direct data matrix [ %d samples x %d channels ]...\n', ...
            size(raw_data, 1), size(raw_data, 2));
    tic;
    acbeam.algorithms.cbf(run_file, arrayData, mesh, cfg, data=raw_data, saveBatch=2^8);
    toc;

    % Option B: Alternatively, pass run_file and let CBF auto-read SCADAS data:
    % acbeam.algorithms.cbf(run_file, arrayData, mesh, cfg, saveBatch=2^8);
else
    fprintf('Run file not found. Generating synthetic signal for demonstration...\n');
    raw_data = randn(round(cfg.freq.SampleRate * 2), 24);
    demo_file = fullfile(pwd, 'synthetic_cbf_run.mat');
    acbeam.algorithms.cbf(demo_file, arrayData, mesh, cfg, data=raw_data, saveBatch=2^8);
end

%% 6. Plot Resulting Acoustic Source Map
fprintf('Plotting acoustic source map at 3000 Hz...\n');
fvec = cfg.freqVector;
[~, k_3000] = min(abs(fvec - 3000));
figure('Color', 'w');
acbeam.results.map(run_file, cfg, k=int16(k_3000), plot=true, freq_Hz=3000);
