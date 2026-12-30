%% Example: Conventional Beamforming (CBF)
% Demonstrates Conventional Beamforming calculation with:
% 1. Standalone synthetic acoustic source line generation (acbeam.synthetic.line)
% 2. Automated loading and beamforming processing (acbeam.algorithms.cbf)
% 3. Acoustic map generation and visualization (acbeam.results.map)
%
% If an external SCADAS/time-series run_file exists, it will use that instead.

clc
clear all
close all

%% 1. Configuration Setup
cleanup_outputs = true; % Set to false to keep generated files in _example_output/

cfg = acbeam.config();
cfg.compute.use_gpu = true;

% Physics & Flow
cfg.physics.U    = 10;
cfg.physics.Mach = cfg.physics.U / cfg.physics.c;

% Frequency parameters
cfg.freq.fRange       = [500 10000];
cfg.freq.BlockOverlap = 0.75;
cfg.freq.nfft         = 16384;
cfg.freq.SampleRate   = 51200;

% Scanning Mesh
cfg.mesh.Lx = 1.0;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = 0.0;
cfg.mesh.Cy = 0.0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;
cfg.mesh.forceIncludeCenter = true;
cfg.mesh.z = 0.645;

% Region of Interest (ROI)
cfg.roi.Rx     = 0.3;
cfg.roi.Ry     = 0.8;
cfg.roi.DeltaX = 0.0;
cfg.roi.DeltaY = 0.0;

% Processing flags
cfg.proc.CW             = 0;
cfg.proc.HardWall       = 1;
cfg.proc.DiagonalRemove = 0;
cfg.proc.PSFNorm        = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

%% 2. Generate Scan Mesh
mesh = acbeam.mesh.build(cfg);

%% 3. Load Microphone Array Coordinates
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
array_file = fullfile(this_dir, 'array24mics.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);
M = size(arrayData, 1);

%% 4. Data Ingestion or Synthetic Source Generation
% Optional path to an external SCADAS or raw time-series run file:
run_file = fullfile(this_dir, 'data', 'run01.mat');
work_dir = fullfile(this_dir, '_example_output');
using_external = isfile(run_file);

if using_external
    fprintf('Found external measurement file: %s\n', run_file);
    cfg.proc.CSMCalculus = 1;
    active_case = run_file;
    
    % Option A: Read time series with read_scadas and pass data directly
    [raw_data, fs] = acbeam.utils.read_scadas(run_file);
    fprintf('Running CBF with direct data matrix [ %d samples x %d channels ]...\n', ...
            size(raw_data, 1), size(raw_data, 2));
    tic;
    acbeam.algorithms.cbf(active_case, arrayData, mesh, cfg, data=raw_data, saveBatch=2^8);
    toc;
else
    fprintf('External run file not found. Generating synthetic line source...\n');
    
    % Define synthetic line source (e.g., slat or trailing-edge spanwise line)
    start_pt = [0.0, -0.4, 0.645];
    end_pt   = [0.0,  0.4, 0.645];
    num_pts  = 1000;
    
    tic;
    [CSM, refSpec, fvec] = acbeam.synthetic.line(arrayData, start_pt, end_pt, cfg.freqVector, ...
        numSources=num_pts, ...
        coherence="incoherent", ...
        amplitude=1.0, ...
        use_gpu=cfg.compute.use_gpu);
    toc;
    
    % Save synthetic CSM to standard structure inside this example folder
    if ~isfolder(work_dir), mkdir(work_dir); end
    active_case = fullfile(work_dir, 'synthetic_cbf_demo.mat');
    acbeam.synthetic.save(active_case, CSM, cfg);
    
    % Load precomputed CSM for beamforming
    cfg.proc.CSMCalculus = 0;
    
    fprintf('Running CBF on synthetic CSM...\n');
    tic;
    acbeam.algorithms.cbf(active_case, arrayData, mesh, cfg, saveBatch=2^8);
    toc;
end

%% 5. Plot Resulting Acoustic Source Map
fprintf('Plotting acoustic source map at 3000 Hz...\n');
fvec = cfg.freqVector;
[~, k_3000] = min(abs(fvec - 3000));
figure('Name', 'CBF Acoustic Source Map', 'Color', 'w');
acbeam.results.map(active_case, cfg, k=int16(k_3000), plot=true, freq_Hz=3000);

if ~using_external
    hold on;
    plot([start_pt(1), end_pt(1)], [start_pt(2), end_pt(2)], 'r--', 'LineWidth', 2.5);
    legend('Acoustic Map', 'Synthetic Source Line', 'Location', 'northeast');
end

%% 6. Optional Cleanup
if cleanup_outputs && ~using_external && isfolder(work_dir)
    rmdir(work_dir, 's');
    fprintf('Cleaned up example output folder: %s\n', work_dir);
end
