%% Test Script: Synthetic Line Source Formulation & Beamforming
% This script tests the implementation of acbeam.synthetic.line
% and verifies that the synthetic CSM can be seamlessly processed by CBF.

clc
clear all
close all

%% 1. Configuration
cleanup_outputs = true; % Set to false to keep generated files in _example_output/

cfg = acbeam.config();
cfg.compute.use_gpu = true;

% Physics
cfg.physics.U = 0; % Static / free-field (or set flow speed)
cfg.physics.Mach = 0;

% Frequency parameters
cfg.freq.fRange = [500 10000];
cfg.freq.SampleRate = 51200;
cfg.freq.nfft = 16384;
cfg.freq.BlockOverlap = 0.75;

% Scanning Mesh & ROI
cfg.mesh.Lx = 1.0;
cfg.mesh.Ly = 1.2;
cfg.mesh.Cx = 0.0;
cfg.mesh.Cy = 0.0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;
cfg.mesh.z = 0.645;
cfg.mesh.forceIncludeCenter = true;

cfg.roi.Rx = 0.3;
cfg.roi.Ry = 1.0;
cfg.roi.DeltaX = 0.0;
cfg.roi.DeltaY = 0.0;

cfg.proc.CSMCalculus = 0; % We will supply the synthetic CSM directly
cfg.proc.DiagonalRemove = 0;
cfg.proc.PSFNorm = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

%% 2. Load Array Coordinates
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
array_file = fullfile(this_dir, 'array24mics.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);
M = size(arrayData, 1);

%% 3. Generate Synthetic Line Source CSM
fprintf('\n--- Generating Synthetic Line Source CSM ---\n');

% Line source along y-axis from -0.5m to +0.5m at z = 0.645m
start_pt = [0.0, -0.5, 0.645];
end_pt   = [0.0,  0.5, 0.645];
num_pts  = 2000; % Number of discretized point monopoles

tic;
[CSM, refSpec, fvec] = acbeam.synthetic.line(arrayData, start_pt, end_pt, cfg.freqVector, ...
    numSources=num_pts, ...
    coherence="incoherent", ...
    amplitude=1.0, ...
    use_gpu=cfg.compute.use_gpu);
toc;

%% 4. Verify CSM Dimensions & Hermitian Symmetry
fprintf('\n--- Verifying CSM Properties ---\n');
fprintf('CSM Dimensions: [%d x %d x %d]\n', size(CSM, 1), size(CSM, 2), size(CSM, 3));

% Check Hermitian symmetry at a test frequency (e.g. index k = 100)
test_k = min(100, size(CSM, 3));
test_slice = CSM(:, :, test_k);
hermitian_error = norm(test_slice - test_slice', 'fro');
fprintf('Hermitian symmetry Frobenius error @ slice %d (%.1f Hz): %e\n', ...
    test_k, fvec(test_k), hermitian_error);

%% 5. Plot CSM Slice Contour
figure('Name', 'Synthetic CSM Slice', 'Color', 'w');
[X, Y] = meshgrid(1:M, 1:M);
contourf(X, Y, 10*log10(abs(test_slice)));
colormap parula; colorbar;
xlabel('Microphone Index'); ylabel('Microphone Index');
set(gca, 'YDir', 'reverse');
title(sprintf('Synthetic CSM Slice @ %.1f Hz', fvec(test_k)));

%% 6. Save Synthetic CSM and Run Conventional Beamforming (CBF)
work_dir = fullfile(this_dir, '_example_output');
if ~isfolder(work_dir), mkdir(work_dir); end
synthetic_case = fullfile(work_dir, 'synthetic_line_test.mat');
acbeam.synthetic.save(synthetic_case, CSM, cfg);

% Generate Scan Mesh
mesh = acbeam.mesh.build(cfg);

% Run CBF loading the synthetic CSM (CSMCalculus = 0)
fprintf('\n--- Running CBF on Synthetic Line Source ---\n');
acbeam.algorithms.cbf(synthetic_case, arrayData, mesh, cfg, saveBatch=128);

% Plot Resulting Acoustic Source Map at 3000 Hz
fprintf('\nPlotting acoustic source map at 3000 Hz...\n');
[~, k_3000] = min(abs(fvec - 3000));
figure('Name', 'CBF Map of Synthetic Line', 'Color', 'w');
acbeam.results.map(synthetic_case, cfg, k=int16(k_3000), plot=true, freq_Hz=3000);
hold on;
plot([start_pt(1) end_pt(1)], [start_pt(2) end_pt(2)], 'r--', 'LineWidth', 2.5);
legend('Source Map', 'Actual Synthetic Line Position');

%% 7. Optional Cleanup
if cleanup_outputs && isfolder(work_dir)
    rmdir(work_dir, 's');
    fprintf('Cleaned up example output folder: %s\n', work_dir);
end

fprintf('\nDone! test_synthetic_line completed.\n');
