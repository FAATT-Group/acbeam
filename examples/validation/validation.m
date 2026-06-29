%% acbeam validation script
%
% This script validates the new acbeam library implementation against
% the legacy USP São Carlos code (USP-CODE) for all available wind tunnel cases.
% It loops through each speed case (9ms_1, 10ms, ..., 19ms), runs the
% conventional beamforming (CBF), integrates the spectrum (with and without
% PSF normalization), and compares the results.
% Validation metrics (max differences) are printed in a summary table,
% and comparison plots are saved to the 'validation_results' folder.

clc
clear all
close all

%% 1. Define Cases and Paths
base_ita_dir = 'E:\Widmark\acbeam-test\ITA-CODE';
base_usp_dir = 'E:\Widmark\acbeam-test\USP-CODE';

if ~isfolder(base_ita_dir) || ~isfolder(base_usp_dir)
    error('Base validation directories not found. Check base_ita_dir and base_usp_dir.');
end

% List of cases to validate
cases = {'9ms_1', '10ms', '11ms', '12ms', '13ms', '14ms', '15ms', '16ms', '17ms', '18ms', '19ms'};
Nc = numel(cases);

% Create folder to save validation plots
plot_save_dir = 'validation_results';
if ~isfolder(plot_save_dir)
    mkdir(plot_save_dir);
end

% Preallocate validation summary table
summary_data = cell(Nc, 4); % [Case, MaxDiffSpecNorm, MaxDiffSpecNoNorm, MaxDiffMap3000]

% Load microphone array coordinates (common to all cases)
opt = detectImportOptions('examples/validation/array24mics.txt');
arrayData = readmatrix('examples/validation/array24mics.txt', opt);

fprintf('========================================================================\n');
fprintf('  ACBEAM MULTI-CASE VALIDATION RUN\n');
fprintf('========================================================================\n');

for ic = 1:Nc
    case_name = cases{ic};
    fprintf('\n>>> Processing Case [%d/%d]: %s <<<\n', ic, Nc, case_name);
    
    run_file = fullfile(base_ita_dir, [case_name '.mat']);
    old_dir  = fullfile(base_usp_dir, case_name);
    
    if ~isfile(run_file)
        warning('Raw signal file not found: %s. Skipping.', run_file);
        continue;
    end
    if ~isfolder(old_dir)
        warning('Legacy USP-CODE directory not found: %s. Skipping.', old_dir);
        continue;
    end
    
    % Parse wind tunnel speed U from case name
    tokens = regexp(case_name, '^(\d+)ms', 'tokens');
    if ~isempty(tokens)
        U = str2double(tokens{1}{1});
    else
        U = 10; % fallback
    end
    
    % Initialize configuration object
    cfg = acbeam.config();
    cfg.compute.use_gpu = true; % Run on GPU if available
    
    % Physics parameters
    cfg.physics.U = U;
    cfg.physics.Mach = cfg.physics.U / cfg.physics.c;
    
    % Frequency parameters
    cfg.freq.BlockOverlap = 0.75; % 75% overlap
    cfg.freq.nfft = 16384;        % FFT size
    cfg.freq.fRange = [0 10000];  % Frequency range
    cfg.freq.DataFraction = 0.51; % Set to 0.51 to match the legacy code's bug (processes only the first 8.17s of the 16s signal due to a hardcoded 50% overlap formula for block count)
    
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
    
    %% 2. Run Conventional Beamforming (CBF)
    fprintf('  Running CBF calculations (GPU=%d)...\n', cfg.compute.use_gpu);
    tic;
    acbeam.algorithms.cbf(run_file, arrayData, mesh, cfg, saveBatch=2^8);
    toc;
    
    %% 3. Compute Spectra (Normalized and Unnormalized)
    fprintf('  Computing spectra...\n');
    cfg.proc.PSFNorm = true;
    [spec_norm, freq_norm] = acbeam.results.spectrum(run_file, cfg, todB=true);
    
    cfg.proc.PSFNorm = false;
    [spec_no_norm, freq_no_norm] = acbeam.results.spectrum(run_file, cfg, todB=true);
    
    %% 4. Load Legacy Data
    % Find old spectrum file dynamically
    old_spec_struct = dir(fullfile(old_dir, 'CBF', 'Spectrum_CBF_*.mat'));
    if isempty(old_spec_struct)
        warning('Legacy spectrum file not found in: %s. Skipping comparisons.', old_dir);
        continue;
    end
    old_spec_file = fullfile(old_spec_struct(1).folder, old_spec_struct(1).name);
    oldBfData = load(old_spec_file);
    
    % Find old map file dynamically (at 3000 Hz)
    old_map_struct = dir(fullfile(old_dir, 'CBF', 'CBF_3000Hz_*.mat'));
    if isempty(old_map_struct)
        warning('Legacy map file not found in: %s. Skipping map comparisons.', old_dir);
        continue;
    end
    old_map_file = fullfile(old_map_struct(1).folder, old_map_struct(1).name);
    old_m = load(old_map_file);
    
    %% 5. Compare Spectra and Map
    % Load new map at 3000 Hz
    [filepath, name, ~] = fileparts(run_file);
    new_map_file = fullfile(filepath, name, 'CBF', acbeam.utils.filename(cfg, name, 'CBF'));
    new_m = load(new_map_file);
    
    [~, idx_3000_new] = min(abs(new_m.fvec - 3000));
    b_new_3000 = abs(new_m.b(:, :, idx_3000_new));
    b_old_3000 = abs(old_m.b(:, :, 1));
    
    % Convert maps to dB re 20 µPa
    Pref2 = (20e-6)^2;
    b_new_3000_db = 10 * log10(b_new_3000 / Pref2);
    b_old_3000_db = 10 * log10(b_old_3000 / Pref2);
    
    % Calculate differences (ignoring NaNs)
    diff_spec_norm = max(abs(spec_norm - oldBfData.Spectrum));
    diff_spec_no_norm = max(abs(spec_no_norm - oldBfData.Spectrum_noPSF));
    diff_map = max(abs(b_new_3000_db(:) - b_old_3000_db(:)));
    
    summary_data{ic, 1} = case_name;
    summary_data{ic, 2} = diff_spec_norm;
    summary_data{ic, 3} = diff_spec_no_norm;
    summary_data{ic, 4} = diff_map;
    
    fprintf('  [Validation] Max Diff Spec (Norm): %.4f dB\n', diff_spec_norm);
    fprintf('  [Validation] Max Diff Spec (No Norm): %.4f dB\n', diff_spec_no_norm);
    fprintf('  [Validation] Max Diff Map @ 3000Hz: %.4f dB\n', diff_map);
    
    %% 6. Generate and Save Comparison Plots
    % Figure 1: Spectrum Comparison
    hFigSpec = figure('Name', ['Spectrum_' case_name], 'Position', [100 100 1000 400], 'Visible', 'off');
    subplot(1, 2, 1)
    semilogx(freq_norm, spec_norm, 'b-', 'LineWidth', 1.5, 'DisplayName', 'acbeam (New)')
    hold on
    semilogx(oldBfData.frequency, oldBfData.Spectrum, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Legacy (Old)')
    hold off
    title('With PSF Normalization')
    xlabel('Frequency [Hz]')
    ylabel('PSD [dB re 20 \muPa]')
    grid on
    legend('Location', 'best')
    
    subplot(1, 2, 2)
    semilogx(freq_no_norm, spec_no_norm, 'b-', 'LineWidth', 1.5, 'DisplayName', 'acbeam (New)')
    hold on
    semilogx(oldBfData.frequency, oldBfData.Spectrum_noPSF, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Legacy (Old)')
    hold off
    title('Without PSF Normalization')
    xlabel('Frequency [Hz]')
    ylabel('PSD [dB re 20 \muPa]')
    grid on
    legend('Location', 'best')
    
    sgtitle(['Spectrum Comparison — Case: ' case_name], 'FontWeight', 'bold')
    saveas(hFigSpec, fullfile(plot_save_dir, ['Spectrum_Comparison_' case_name '.png']), 'png');
    close(hFigSpec);
    
    % Figure 2: Map Comparison (Side-by-side)
    hFigMap = figure('Name', ['Map_' case_name], 'Position', [100 100 1200 500], 'Visible', 'off');
    t = tiledlayout(hFigMap, 1, 2, 'TileSpacing', 'Compact', 'Padding', 'Compact');
    
    max_level = max([b_new_3000_db(:); b_old_3000_db(:)]);
    c_lim = [max_level - 15, max_level];
    [X_old, Y_old] = meshgrid(old_m.x, old_m.y);
    X_new = new_m.mesh.X;
    Y_new = new_m.mesh.Y;
    
    nexttile
    contourf(X_old, Y_old, b_old_3000_db, 20, 'LineColor', 'none')
    clim(c_lim); colorbar; colormap('jet'); axis equal tight;
    title(sprintf('Legacy Code (3000 Hz) - Max: %.1f dB', max(b_old_3000_db(:))))
    xlabel('x [m]'); ylabel('y [m]');
    
    nexttile
    contourf(X_new, Y_new, b_new_3000_db, 20, 'LineColor', 'none')
    clim(c_lim); colorbar; colormap('jet'); axis equal tight;
    title(sprintf('acbeam Library (3000 Hz) - Max: %.1f dB', max(b_new_3000_db(:))))
    xlabel('x [m]'); ylabel('y [m]');
    
    title(t, ['Conventional Beamforming Acoustic Source Maps at 3000 Hz [dB] — Case: ' case_name], 'FontSize', 12, 'FontWeight', 'bold')
    saveas(hFigMap, fullfile(plot_save_dir, ['Map_Comparison_' case_name '.png']), 'png');
    close(hFigMap);
    
    % Figure 3: Call acbeam.results.map to test the new plotting function
    % This will render with the new flipped X-axis and ROI outline
    hFigNewPlot = figure('Visible', 'off');
    acbeam.results.map(run_file, cfg, k=int16(idx_3000_new), plot=true, freq_Hz=3000);
    hFigNewPlotActive = gcf;
    saveas(hFigNewPlotActive, fullfile(plot_save_dir, ['acbeam_map_styled_' case_name '.png']), 'png');
    close(hFigNewPlotActive);
    if hFigNewPlotActive ~= hFigNewPlot
        close(hFigNewPlot);
    end
end

%% 7. Print Final Summary Table
fprintf('\n========================================================================\n');
fprintf('  VALIDATION SUMMARY TABLE (Differences in dB)\n');
fprintf('========================================================================\n');
fprintf('%-10s | %-18s | %-20s | %-15s\n', 'Case', 'MaxDiff Spec(Norm)', 'MaxDiff Spec(NoNorm)', 'MaxDiff Map(3k)');
fprintf('------------------------------------------------------------------------\n');
for ic = 1:Nc
    if ~isempty(summary_data{ic, 1})
        fprintf('%-10s | %-18.4f | %-20.4f | %-15.4f\n', ...
            summary_data{ic, 1}, summary_data{ic, 2}, summary_data{ic, 3}, summary_data{ic, 4});
    end
end
fprintf('========================================================================\n');
fprintf('All validation plots saved to the folder: %s\n', fullfile(pwd, plot_save_dir));
fprintf('Validation complete.\n');
