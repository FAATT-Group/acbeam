%% acbeam validation script
%
% This script validates the new acbeam library implementation against
% the legacy USP São Carlos code (USP-CODE).
% It performs conventional beamforming (CBF) on a 16s wind tunnel data file
% (10ms.mat, named after wind tunnel speed U=10 m/s), computes the frequency
% spectrum (with and without PSF normalization), and compares the outputs.
% Finally, it plots the spatial source maps at 3000 Hz.

clc
clear all
close all

%% 1. Configuration & Paths Setup

% Input signal file path (new implementation directory)
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';
if ~isfile(run_file)
    error('Raw signal file not found: %s', run_file);
end

% Legacy code directory paths for validation data
old_dir = 'E:\Widmark\acbeam-test\USP-CODE\10ms';
old_spec_file = fullfile(old_dir, 'CBF', 'Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat');
old_map_file = fullfile(old_dir, 'CBF', 'CBF_3000Hz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat');

if ~isfile(old_spec_file) || ~isfile(old_map_file)
    error('Legacy verification files not found in: %s', old_dir);
end

% Load raw signal to get length
data = load(run_file);
names = fieldnames(data);
Nsamples = data.(names{1}).x_values.number_of_values;
clear data

% Initialize configuration object
cfg = acbeam.config();
cfg.compute.use_gpu = true; % Run on GPU if available

% Physics parameters (freestream velocity 10 m/s)
cfg.physics.U = 10;
cfg.physics.Mach = cfg.physics.U / cfg.physics.c;

% Frequency parameters
cfg.freq.BlockOverlap = 0.75; % 75% overlap
cfg.freq.nfft = 16384;        % FFT size
cfg.freq.fRange = [0 10000];  % Frequency range

% Scan Mesh configuration
cfg.mesh.Lx = 1.0;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = 0.0;
cfg.mesh.Cy = 0.0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;
cfg.mesh.z = 0.645;
cfg.mesh.forceIncludeCenter = true;

% Region of Interest (ROI) for spectrum integration
cfg.roi.Rx = 0.3;
cfg.roi.Ry = 0.8;
cfg.roi.DeltaX = 0.025;
cfg.roi.DeltaY = 0.0; 

% Processing options
cfg.proc.CSMCalculus = 1;     % Compute CSM
cfg.proc.CW = 0;              % No coherence weighting
cfg.proc.HardWall = 1;        % Discount 6 dB (HardWall correction)
cfg.proc.DiagonalRemove = 1;  % Enable Diagonal Removal

% Generate scan mesh grid points
mesh = acbeam.mesh.build(cfg);

% Load microphone array coordinates
opt = detectImportOptions('examples/validation/array24mics.txt');
arrayData = readmatrix('examples/validation/array24mics.txt', opt);


%% 2. Run Conventional Beamforming (CBF)

fprintf('[Validation] Running CBF calculations (GPU=%d)...\n', cfg.compute.use_gpu);
tic;
acbeam.algorithms.cbf(run_file, arrayData, mesh, cfg, saveBatch=2^8);
toc;


%% 3. Spectrum Validation (Normalized by PSF)

fprintf('[Validation] Computing spectrum with PSF normalization...\n');
cfg.proc.PSFNorm = true;
[spec_norm, freq_norm] = acbeam.results.spectrum(run_file, cfg, todB=true);

% Load legacy spectrum for comparison
oldBfData = load(old_spec_file);

% Plot spectrum with PSF normalization comparison
figure('Name', 'Spectrum Comparison (With PSF Normalization)', 'Position', [100 100 800 500])
semilogx(freq_norm, spec_norm, 'b-', 'LineWidth', 1.5, 'DisplayName', 'acbeam (New)')
hold on
semilogx(oldBfData.frequency, oldBfData.Spectrum, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Legacy (Old)')
hold off
title('Spectrum Comparison (With PSF Normalization)', 'FontSize', 12)
xlabel('Frequency [Hz]', 'FontSize', 10)
ylabel('PSD [dB re 20 \muPa]', 'FontSize', 10)
grid on
legend('Location', 'best')
ylim([0, max(spec_norm) + 5])


%% 4. Spectrum Validation (Without PSF Normalization)

fprintf('[Validation] Computing spectrum without PSF normalization...\n');
cfg.proc.PSFNorm = false;
[spec_no_norm, freq_no_norm] = acbeam.results.spectrum(run_file, cfg, todB=true);

% Plot spectrum without PSF normalization comparison
figure('Name', 'Spectrum Comparison (Without PSF Normalization)', 'Position', [150 150 800 500])
semilogx(freq_no_norm, spec_no_norm, 'b-', 'LineWidth', 1.5, 'DisplayName', 'acbeam (New)')
hold on
semilogx(oldBfData.frequency, oldBfData.Spectrum_noPSF, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Legacy (Old)')
hold off
title('Spectrum Comparison (Without PSF Normalization)', 'FontSize', 12)
xlabel('Frequency [Hz]', 'FontSize', 10)
ylabel('PSD [dB re 20 \muPa]', 'FontSize', 10)
grid on
legend('Location', 'best')
ylim([0, max(spec_no_norm) + 5])


%% 5. Spatial Source Map Comparison (at 3000 Hz)

fprintf('[Validation] Comparing spatial beamforming maps at 3000 Hz...\n');

% Load new beamforming map file
[filepath, name, ~] = fileparts(run_file);
new_map_file = fullfile(filepath, name, 'CBF', acbeam.utils.filename(cfg, name, 'CBF'));
new_m = load(new_map_file);

% Align frequency index for 3000 Hz in the new map
[~, idx_3000_new] = min(abs(new_m.fvec - 3000));
b_new_3000 = abs(new_m.b(:, :, idx_3000_new));

% Load old map at 3000 Hz
old_m = load(old_map_file);
b_old_3000 = abs(old_m.b(:, :, 1));

% Convert maps to dB re 20 µPa
Pref2 = (20e-6)^2;
b_new_3000_db = 10 * log10(b_new_3000 / Pref2);
b_old_3000_db = 10 * log10(b_old_3000 / Pref2);

% Define dynamic range for plotting [dB]
max_level = max([b_new_3000_db(:); b_old_3000_db(:)]);
c_lim = [max_level - 15, max_level]; % 15 dB dynamic range

% Create/retrieve grids for plotting
[X_old, Y_old] = meshgrid(old_m.x, old_m.y);
X_new = new_m.mesh.X;
Y_new = new_m.mesh.Y;

% Plot side-by-side spatial maps comparison
figure('Name', 'Spatial Map Comparison at 3000 Hz', 'Position', [200 200 1200 500])
t = tiledlayout(1, 2, 'TileSpacing', 'Compact', 'Padding', 'Compact');

% Left tile: Legacy USP-CODE
nexttile
contourf(X_old, Y_old, b_old_3000_db, 20, 'LineColor', 'none')
clim(c_lim)
colorbar
colormap('jet')
title(sprintf('Legacy Code (3000 Hz) - Max: %.1f dB', max(b_old_3000_db(:))), 'FontSize', 11)
xlabel('x [m]')
ylabel('y [m]')
axis equal tight

% Right tile: New acbeam library
nexttile
contourf(X_new, Y_new, b_new_3000_db, 20, 'LineColor', 'none')
clim(c_lim)
colorbar
colormap('jet')
title(sprintf('acbeam Library (3000 Hz) - Max: %.1f dB', max(b_new_3000_db(:))), 'FontSize', 11)
xlabel('x [m]')
ylabel('y [m]')
axis equal tight

title(t, 'Conventional Beamforming Acoustic Source Maps at 3000 Hz [dB re 20 \muPa]', 'FontSize', 14, 'FontWeight', 'bold')

fprintf('[Validation] Complete. All comparisons plotted successfully.\n');
