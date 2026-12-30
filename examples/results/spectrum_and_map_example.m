%% Example: Spectrum and Acoustic Source Map
% Demonstrates:
% 1. Integration of acoustic power in a Region of Interest (ROI) -> acbeam.results.spectrum
% 2. 2D Acoustic Source Map reconstruction -> acbeam.results.map
% 3. Comparison of the integrated beamforming spectrum against the analytical
%    synthetic ground-truth PSD (acbeam.synthetic.line)
%
% If an external measurement file is provided, it processes that file. Otherwise,
% it generates and processes a synthetic line source automatically.

clc
clear all
close all

%% 1. Configuration Object
cleanup_outputs = true; % Set to false to keep generated files in _example_output/

cfg = acbeam.config();
cfg.compute.use_gpu = true;

% Wind tunnel / physical flow conditions
cfg.physics.U    = 10;
cfg.physics.Mach = cfg.physics.U / cfg.physics.c;

% Frequency range
cfg.freq.fRange       = [500 8000];
cfg.freq.SampleRate   = 51200;
cfg.freq.nfft         = 16384;
cfg.freq.BlockOverlap = 0.75;

% Scanning Mesh
cfg.mesh.Lx = 1.0;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = 0.0;
cfg.mesh.Cy = 0.0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;
cfg.mesh.forceIncludeCenter = true;
cfg.mesh.z = 0.645;

% Region of Interest (ROI) covering the source
cfg.roi.Rx     = 0.3;
cfg.roi.Ry     = 0.8;
cfg.roi.DeltaX = 0.0;
cfg.roi.DeltaY = 0.0;

% Processing settings
cfg.proc.CW             = 0;
cfg.proc.HardWall       = 1;
cfg.proc.DiagonalRemove = 0;
cfg.proc.PSFNorm        = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

%% 2. Load Array Coordinates
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
array_file = fullfile(this_dir, '..', 'algorithms', 'array24mics.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);
mesh = acbeam.mesh.build(cfg);

%% 3. Check External Data or Generate Synthetic Line Source
run_file = fullfile(this_dir, 'data', 'run01.mat');
work_dir = fullfile(this_dir, '_example_output');
using_external = isfile(run_file);
has_ground_truth = false;

if using_external
    fprintf('Found external measurement file: %s\n', run_file);
    active_case = run_file;
    
    % If CBF not computed yet, compute it
    cfg.proc.CSMCalculus = 1;
    acbeam.algorithms.cbf(active_case, arrayData, mesh, cfg, saveBatch=256);
else
    fprintf('External run file not found. Generating synthetic line source...\n');
    has_ground_truth = true;
    
    % Line source along spanwise y-axis from -0.3m to +0.3m at z = 0.645m
    start_pt = [0.0, -0.3, 0.645];
    end_pt   = [0.0,  0.3, 0.645];
    num_pts  = 1000;
    
    [CSM, refSpec, fvec] = acbeam.synthetic.line(arrayData, start_pt, end_pt, cfg.freqVector, ...
        numSources=num_pts, ...
        coherence="incoherent", ...
        amplitude=1.0, ...
        use_gpu=cfg.compute.use_gpu);
    
    if ~isfolder(work_dir), mkdir(work_dir); end
    active_case = fullfile(work_dir, 'synthetic_results_demo.mat');
    acbeam.synthetic.save(active_case, CSM, cfg);
    
    % Compute CBF from the synthetic CSM
    cfg.proc.CSMCalculus = 0;
    fprintf('Computing CBF source maps...\n');
    acbeam.algorithms.cbf(active_case, arrayData, mesh, cfg, saveBatch=256);
end

%% 4. Compute and Plot Integrated ROI Spectrum
fprintf('\n--- Integrating ROI Acoustic Spectrum ---\n');
tic;
[spec_dB, freq, mf] = acbeam.results.spectrum(active_case, cfg, todB=true);
toc;

figure('Name', 'ROI Acoustic Spectrum', 'Color', 'w');
semilogx(freq, spec_dB, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Integrated CBF Spectrum');
hold on;

if has_ground_truth
    ref_dB = refSpec; % refSpec is already in dB ref 20 uPa
    semilogx(freq, ref_dB, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Ground Truth PSD (refSpec)');
end

grid on;
title('ROI Acoustic Spectrum Analysis');
xlabel('Frequency [Hz]');
ylabel('PSD [dB ref 20 \muPa^2/Hz]');
legend('Location', 'northeast');
xlim([cfg.freq.fRange(1), cfg.freq.fRange(2)]);

%% 5. Plot 2D Acoustic Source Map
target_freq = 3000; % [Hz]
[~, k] = min(abs(cfg.freqVector - target_freq));
actual_freq = cfg.freqVector(k);

fprintf('\n--- Generating 2D Acoustic Source Map at %.1f Hz ---\n', actual_freq);
figure('Name', sprintf('Acoustic Source Map @ %.0f Hz', actual_freq), 'Color', 'w');
acbeam.results.map(active_case, cfg, k=int16(k), plot=true, freq_Hz=actual_freq);

if has_ground_truth
    hold on;
    plot([start_pt(1) end_pt(1)], [start_pt(2) end_pt(2)], 'r--', 'LineWidth', 2.5);
    legend('Acoustic Map', 'Synthetic Source Position');
end

%% 6. Optional Cleanup
if cleanup_outputs && ~using_external && isfolder(work_dir)
    rmdir(work_dir, 's');
    fprintf('Cleaned up example output folder: %s\n', work_dir);
end
