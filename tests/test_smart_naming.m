function tests = test_smart_naming
    tests = functiontests(localfunctions);
end

function test_naming_and_backward_compatibility(testCase)
    fprintf('=== RUNNING test_smart_naming ===\n');

    % 1. Config tests
    cfg = acbeam.config.default();
    assert(strcmp(cfg.proc.namingStyle, 'compact'), 'Default namingStyle should be compact');
    
    cfg.proc.namingStyle = 'clean';
    acbeam.config.validate(cfg);

    cfg.proc.namingStyle = 'legacy';
    acbeam.config.validate(cfg);
    
    cfg.proc.namingStyle = 'compact';
    acbeam.config.validate(cfg);

    has_error = false;
    try
        cfg.proc.namingStyle = 'invalid_style';
        acbeam.config.validate(cfg);
    catch
        has_error = true;
    end
    assert(has_error, 'Invalid namingStyle must throw error');
    cfg.proc.namingStyle = 'compact';
    fprintf('[PASS] Config tests passed.\n');

    % 2. Filename unit tests with reference parameters
    cfg.freq.SampleRate = 51200;
    cfg.freq.BlockOverlap = 0.75;
    cfg.mesh.Lx = 1.5;
    cfg.mesh.Ly = 0.475;
    cfg.mesh.gridx = 0.04;
    cfg.mesh.gridy = 0.04;
    cfg.mesh.Cx = 0;
    cfg.mesh.Cy = 0;
    cfg.mesh.z = 0.49475;

    run_name = 'BG_Bare_Tunnel_V11mps_acoustics_RUN017';
    
    % Default compact
    fn_compact = acbeam.utils.filename(cfg, run_name, 'CBF');
    expected_compact = 'CBF_51k_ov75_L1.500_0.475_d0.040_0.040_C0.00_0.00_z0.495.mat';
    assert(strcmp(fn_compact, expected_compact), ...
        sprintf('Expected "%s", got "%s"', expected_compact, fn_compact));
    fprintf('Compact filename: %s (Length: %d)\n', fn_compact, strlength(fn_compact));
    assert(strlength(fn_compact) <= 60, 'Compact filename should be <= 60 chars');

    % Clean style
    cfg.proc.namingStyle = 'clean';
    fn_clean = acbeam.utils.filename(cfg, run_name, 'CBF');
    assert(~contains(fn_clean, run_name), 'Clean filename must NOT contain run_name');
    assert(startsWith(fn_clean, 'CBF_51200Hz_Overlap_0.75_'), 'Clean filename format');
    fprintf('Clean filename:   %s (Length: %d)\n', fn_clean, strlength(fn_clean));

    % Explicit legacy
    cfg.proc.namingStyle = 'legacy';
    fn_legacy = acbeam.utils.filename(cfg, run_name, 'CBF');
    assert(contains(fn_legacy, run_name), 'Legacy filename MUST contain run_name');
    assert(endsWith(fn_legacy, sprintf('_%s.mat', run_name)), 'Legacy filename must end with _<run_name>.mat');
    fprintf('Legacy filename:  %s (Length: %d)\n', fn_legacy, strlength(fn_legacy));
    cfg.proc.namingStyle = 'compact';

    % Multiple algorithms test (DBF, CLEAN, DAMAS)
    fn_dbf   = acbeam.utils.filename(cfg, run_name, 'DBF');
    fn_clean_algo = acbeam.utils.filename(cfg, run_name, 'CLEAN');
    fn_damas = acbeam.utils.filename(cfg, run_name, 'DAMAS');
    assert(startsWith(fn_dbf, 'DBF_51k_ov75_'), 'DBF filename must start with DBF_51k_ov75_');
    assert(startsWith(fn_clean_algo, 'CLEAN_51k_ov75_'), 'CLEAN filename must start with CLEAN_51k_ov75_');
    assert(startsWith(fn_damas, 'DAMAS_51k_ov75_'), 'DAMAS filename must start with DAMAS_51k_ov75_');
    fprintf('[PASS] Algorithm naming tests (CBF, DBF, CLEAN, DAMAS) passed.\n');

    % Prefix test (Spec_)
    fn_spec = acbeam.utils.filename(cfg, run_name, 'CBF', prefix='Spec_');
    expected_spec = 'Spec_CBF_51k_ov75_L1.500_0.475_d0.040_0.040_C0.00_0.00_z0.495_R0.300_0.300_dC0.00_0.00.mat';
    assert(strcmp(fn_spec, expected_spec), ...
        sprintf('Expected "%s", got "%s"', expected_spec, fn_spec));
    fprintf('Spectrum filename: %s (Length: %d)\n', fn_spec, strlength(fn_spec));
    fprintf('[PASS] Prefix tests passed.\n');

    % 3. Intelligent fallback test on disk
    test_dir = fullfile(tempdir, 'acbeam_test_smart_naming');
    if exist(test_dir, 'dir'), rmdir(test_dir, 's'); end
    mkdir(test_dir);
    cleanupObj = onCleanup(@() cleanup_test_dir(test_dir));

    % Case A: Only legacy file exists on disk, but cfg is set to 'compact'
    legacy_file_path = fullfile(test_dir, fn_legacy);
    fid = fopen(legacy_file_path, 'w');
    fwrite(fid, 'dummy_legacy_content');
    fclose(fid);

    [resolved_fn, resolved_path] = acbeam.utils.filename(cfg, run_name, 'CBF', dirpath=test_dir);
    assert(strcmp(resolved_fn, fn_legacy), 'Should fall back to existing legacy file when compact does not exist');
    assert(strcmp(resolved_path, legacy_file_path), 'Resolved path should match legacy file path');
    fprintf('[PASS] Fallback from compact -> legacy passed.\n');

    % Case B: Both exist -> should respect cfg.proc.namingStyle ('compact')
    compact_file_path = fullfile(test_dir, fn_compact);
    fid = fopen(compact_file_path, 'w');
    fwrite(fid, 'dummy_compact_content');
    fclose(fid);

    [resolved_fn2, resolved_path2] = acbeam.utils.filename(cfg, run_name, 'CBF', dirpath=test_dir);
    assert(strcmp(resolved_fn2, fn_compact), 'Should prefer compact when both exist and style is compact');
    fprintf('[PASS] Preferred style resolution passed.\n');

    % 4. Integration test: Run CBF with synthetic line and verify compact save + map + spectrum
    fprintf('Running CBF integration test...\n');
    array_coords = [
        0.00, 0.00, 0;
        0.10, 0.00, 0;
        -0.10, 0.00, 0;
        0.00, 0.10, 0;
        0.00, -0.10, 0
    ];
    cfg.freq.SampleRate = 51200;
    cfg.freq.nfft = 4096;
    cfg.freq.fRange = [1000 1025]; % just 2 frequency bins
    cfg.mesh.Lx = 0.2;
    cfg.mesh.Ly = 0.2;
    cfg.mesh.gridx = 0.05;
    cfg.mesh.gridy = 0.05;
    cfg.mesh.z = 0.5;
    cfg.roi.Rx = 0.1;
    cfg.roi.Ry = 0.1;
    cfg.proc.CSMCalculus = 0; % use precomputed CSM
    cfg.proc.DiagonalRemove = 0;
    cfg.compute.use_gpu = false;

    mesh = acbeam.mesh.build(cfg);

    % Create synthetic CSM
    Nf = numel(cfg.freqVector);
    M = size(array_coords, 1);
    CSM = zeros(M, M, Nf);
    for k = 1:Nf
        CSM(:,:,k) = eye(M);
    end

    csm_file = fullfile(test_dir, 'synthetic_run.mat');
    save(csm_file, 'CSM');

    % Pre-save CSM in the folder and format acbeam expects: <filepath>/<name>/CSM_<fs>Hz_Overlap_<ov>_<name>.mat
    csm_run_dir = fullfile(test_dir, 'synthetic_run');
    mkdir(csm_run_dir);
    nameCSM = sprintf('CSM_%dHz_Overlap_%.2f_synthetic_run.mat', cfg.freq.SampleRate, cfg.freq.BlockOverlap);
    save(fullfile(csm_run_dir, nameCSM), 'CSM', '-v7.3');

    % Run CBF
    acbeam.algorithms.cbf(csm_file, array_coords, mesh, cfg);

    % Verify compact file exists in CBF folder
    cbf_dir = fullfile(csm_run_dir, 'CBF');
    compact_cbf_name = acbeam.utils.filename(cfg, 'synthetic_run', 'CBF');
    compact_cbf_path = fullfile(cbf_dir, compact_cbf_name);
    assert(isfile(compact_cbf_path), 'CBF file should exist with compact name');
    cbf_info = dir(compact_cbf_path);
    assert(cbf_info.bytes > 0, 'CBF file must be non-zero bytes');
    fprintf('[PASS] CBF execution and compact file output verified (bytes = %d, file = %s).\n', ...
        cbf_info.bytes, compact_cbf_name);

    % Verify map loads it
    [b_k, loaded_mesh] = acbeam.results.map(csm_file, cfg, k=int16(1));
    assert(~isempty(b_k), 'Map should load acoustic map');
    fprintf('[PASS] Map load verified.\n');

    % Verify spectrum computes and saves with compact name
    [spec, freq] = acbeam.results.spectrum(csm_file, cfg);
    assert(numel(spec) == Nf, 'Spectrum must match number of frequencies');
    compact_spec_name = acbeam.utils.filename(cfg, 'synthetic_run', 'CBF', prefix='Spec_');
    assert(isfile(fullfile(cbf_dir, compact_spec_name)), 'Spectrum file must exist with compact Spec_ name');
    fprintf('[PASS] Spectrum calculation and compact file output verified (file = %s).\n', compact_spec_name);

    % 5. Test 0-byte safeguard in cbf.m
    fprintf('Testing 0-byte corrupt file safeguard in cbf.m...\n');
    % Force compact file to be 0 bytes
    fid = fopen(compact_cbf_path, 'w');
    fclose(fid);
    corrupt_info = dir(compact_cbf_path);
    assert(corrupt_info.bytes == 0, 'Test file should be 0 bytes');

    % Running cbf should detect 0 bytes, remove it, and recompute cleanly
    acbeam.algorithms.cbf(csm_file, array_coords, mesh, cfg);
    repaired_info = dir(compact_cbf_path);
    assert(repaired_info.bytes > 0, 'Corrupt file should be removed and recreated with non-zero bytes');
    fprintf('[PASS] 0-byte safeguard successfully recovered from corrupted file.\n');

    % 6. Test Multi-ROI Spectrum Conflict Resolution
    fprintf('Testing Multi-ROI spectrum conflict prevention...\n');
    % ROI 1: Propeller region
    cfg_roi1 = cfg;
    cfg_roi1.roi.Rx = 0.12;
    cfg_roi1.roi.Ry = 0.12;
    cfg_roi1.roi.DeltaX = 0.0;
    cfg_roi1.roi.DeltaY = 0.0;
    cfg_roi1.roi.tag = 'prop';
    [spec1, freq1] = acbeam.results.spectrum(csm_file, cfg_roi1);

    % ROI 2: Airfoil / offset region
    cfg_roi2 = cfg;
    cfg_roi2.roi.Rx = 0.06;
    cfg_roi2.roi.Ry = 0.08;
    cfg_roi2.roi.DeltaX = 0.03;
    cfg_roi2.roi.DeltaY = -0.02;
    cfg_roi2.roi.tag = 'airfoil';
    [spec2, freq2] = acbeam.results.spectrum(csm_file, cfg_roi2);

    % Verify both spectrum files exist on disk simultaneously
    spec1_name = acbeam.utils.filename(cfg_roi1, 'synthetic_run', 'CBF', prefix='Spec_');
    spec2_name = acbeam.utils.filename(cfg_roi2, 'synthetic_run', 'CBF', prefix='Spec_');
    assert(~strcmp(spec1_name, spec2_name), 'Spectrum filenames for different ROIs MUST be distinct');
    assert(isfile(fullfile(cbf_dir, spec1_name)), 'Spectrum 1 must exist on disk');
    assert(isfile(fullfile(cbf_dir, spec2_name)), 'Spectrum 2 must exist on disk');

    % Test reload with load=true
    [spec1_loaded, freq1_loaded] = acbeam.results.spectrum(csm_file, cfg_roi1, load=true);
    [spec2_loaded, freq2_loaded] = acbeam.results.spectrum(csm_file, cfg_roi2, load=true);
    assert(isequal(spec1, spec1_loaded), 'Loaded spectrum 1 must match computed spectrum 1');
    assert(isequal(spec2, spec2_loaded), 'Loaded spectrum 2 must match computed spectrum 2');
    fprintf('[PASS] Multi-ROI spectra persist independently and reload without conflicts.\n');

    % 7. Test Missing DeltaX/DeltaY Field Robustness
    fprintf('Testing missing DeltaX/DeltaY field handling...\n');
    cfg_minimal = cfg;
    cfg_minimal.roi = struct('Rx', 0.15, 'Ry', 0.15); % no DeltaX, DeltaY, tag
    fn_minimal = acbeam.utils.filename(cfg_minimal, 'synthetic_run', 'CBF', prefix='Spec_');
    assert(contains(fn_minimal, 'R0.150_0.150_dC0.00_0.00'), 'Minimal ROI struct must default to dC0.00_0.00');
    [spec_min, freq_min] = acbeam.results.spectrum(csm_file, cfg_minimal);
    assert(~isempty(spec_min), 'Spectrum computation must succeed with minimal ROI struct');
    fprintf('[PASS] Minimal ROI struct without DeltaX/DeltaY works seamlessly.\n');

    % 8. Test Millimeter Offset Precision (Sub-centimeter Resolution)
    fprintf('Testing millimeter offset adaptive precision...\n');
    cfg_mm1 = cfg;
    cfg_mm1.roi.Rx = 0.10; cfg_mm1.roi.Ry = 0.10;
    cfg_mm1.roi.DeltaX = 0.020; cfg_mm1.roi.DeltaY = 0.0;
    fn_mm1 = acbeam.utils.filename(cfg_mm1, 'synthetic_run', 'CBF', prefix='Spec_');

    cfg_mm2 = cfg;
    cfg_mm2.roi.Rx = 0.10; cfg_mm2.roi.Ry = 0.10;
    cfg_mm2.roi.DeltaX = 0.025; cfg_mm2.roi.DeltaY = 0.0; % 5 mm difference
    fn_mm2 = acbeam.utils.filename(cfg_mm2, 'synthetic_run', 'CBF', prefix='Spec_');

    assert(~strcmp(fn_mm1, fn_mm2), 'Millimeter offsets must yield distinct filenames without collision');
    assert(contains(fn_mm2, 'dC0.025_0.000'), 'Millimeter precision should format with 3 decimals');
    fprintf('[PASS] Millimeter offset adaptive precision verified (%s vs %s).\n', fn_mm1, fn_mm2);

    % 9. Test Load Protection against Mismatched ROIs
    fprintf('Testing load=true protection against mismatched ROIs...\n');
    cfg_nonexistent = cfg;
    cfg_nonexistent.roi.Rx = 0.01;
    cfg_nonexistent.roi.Ry = 0.01;
    error_caught = false;
    try
        acbeam.results.spectrum(csm_file, cfg_nonexistent, load=true);
    catch ME
        error_caught = true;
    end
    assert(error_caught, 'load=true must throw an error when requested ROI has not been computed');
    fprintf('[PASS] load=true correctly refused to return corrupt/unmatched ROI data.\n');

    % 10. Test Long Path (>= 260 characters) Spectrum Save & Load
    fprintf('Testing Spectrum save and load on paths >= 260 characters...\n');
    t_long_base = fullfile(tempdir, 'acbeam_test_longpath');
    if exist(t_long_base, 'dir'), rmdir(t_long_base, 's'); end
    fn_spec_test = acbeam.utils.filename(cfg, 'run_long', 'CBF', prefix='Spec_');
    fn_cbf_test  = acbeam.utils.filename(cfg, 'run_long', 'CBF');
    target_len = 265;
    pad_len = target_len - strlength(t_long_base) - strlength(fn_spec_test) - strlength('run_long') - strlength('CBF') - 4;
    if pad_len > 0
        deep_dir = fullfile(t_long_base, repmat('d', 1, pad_len));
    else
        deep_dir = t_long_base;
    end
    cbf_dir_long = fullfile(deep_dir, 'run_long', 'CBF');
    [~, ~] = mkdir(cbf_dir_long);
    long_run_file = fullfile(deep_dir, 'run_long.mat');

    % Create minimal CBF map file in the deep path
    mesh_synth = acbeam.mesh.build(cfg);
    cbf_data = struct('mesh', mesh_synth, 'freq', cfg.freqVector, ...
        'b', ones(mesh_synth.gridSize(1), mesh_synth.gridSize(2), numel(cfg.freqVector)), ...
        'PSF', ones(mesh_synth.gridSize(1), mesh_synth.gridSize(2)));
    save(fullfile(cbf_dir_long, fn_cbf_test), '-struct', 'cbf_data', '-v7');

    % Compute and save spectrum at long path (>= 260 chars)
    [spec_lp, freq_lp] = acbeam.results.spectrum(long_run_file, cfg);
    assert(~isempty(spec_lp), 'Spectrum computed at long path must not be empty');

    % Load spectrum at long path with load=true
    [spec_lp_loaded, freq_lp_loaded] = acbeam.results.spectrum(long_run_file, cfg, load=true);
    assert(isequal(spec_lp, spec_lp_loaded), 'Loaded spectrum at long path must match computed spectrum');

    if exist(t_long_base, 'dir'), rmdir(t_long_base, 's'); end
    fprintf('[PASS] Spectrum save and load on paths >= 260 characters verified successfully.\n');

    % 11. Test todB conversion on load=true (Pa²/Hz <-> dB)
    fprintf('Testing todB conversion on load=true...\n');
    cfg_todB = cfg;
    % Save with todB = true
    [spec_db_saved, freq_db] = acbeam.results.spectrum(csm_file, cfg_todB, todB=true);
    % Reload with todB = false
    [spec_lin_loaded, ~] = acbeam.results.spectrum(csm_file, cfg_todB, todB=false, load=true);
    Pref2 = (20e-6)^2;
    expected_lin = Pref2 * 10.^(spec_db_saved / 10);
    assert(max(abs(spec_lin_loaded - expected_lin)) < 1e-6, ...
        'load=true with todB=false must correctly convert stored dB to linear Pa^2/Hz');

    % Save with todB = false
    [spec_lin_saved, ~] = acbeam.results.spectrum(csm_file, cfg_todB, todB=false);
    % Reload with todB = true
    [spec_db_loaded, ~] = acbeam.results.spectrum(csm_file, cfg_todB, todB=true, load=true);
    expected_db = 10 * log10(spec_lin_saved ./ Pref2);
    assert(max(abs(spec_db_loaded - expected_db)) < 1e-6, ...
        'load=true with todB=true must correctly convert stored linear to dB');
    fprintf('[PASS] todB bidirectional conversion on load=true verified successfully.\n');

    % 12. Test ROI offset DeltaX/DeltaY mismatch validation on load=true
    fprintf('Testing ROI offset DeltaX/DeltaY validation on load=true...\n');
    cfg_offset = cfg;
    cfg_offset.roi.Rx = 0.20;
    cfg_offset.roi.Ry = 0.20;
    cfg_offset.roi.DeltaX = 0.05;
    cfg_offset.roi.DeltaY = 0.02;
    [~, ~] = acbeam.results.spectrum(csm_file, cfg_offset);

    % Try reloading with mismatched offset but same dimensions
    cfg_mismatch = cfg_offset;
    cfg_mismatch.roi.DeltaX = 0.00;
    error_offset = false;
    try
        acbeam.results.spectrum(csm_file, cfg_mismatch, load=true);
    catch
        error_offset = true;
    end
    assert(error_offset, 'load=true must reject data with mismatched DeltaX/DeltaY');
    fprintf('[PASS] ROI offset DeltaX/DeltaY mismatch validation verified successfully.\n');

    % 13. Test Corrupt (non-zero byte) Spectrum File Recovery
    fprintf('Testing corrupt non-zero-byte spectrum file recovery...\n');
    spec_fn = acbeam.utils.filename(cfg_offset, 'synthetic_run', 'CBF', prefix='Spec_');
    spec_path = fullfile(cbf_dir, spec_fn);
    fid_corrupt = fopen(spec_path, 'w');
    fwrite(fid_corrupt, [1 2 3 4 5], 'uint8'); % invalid truncated file
    fclose(fid_corrupt);

    error_corrupt = false;
    try
        acbeam.results.spectrum(csm_file, cfg_offset, load=true);
    catch
        error_corrupt = true;
    end
    assert(error_corrupt, 'Corrupted spectrum file should raise an error on load=true');
    assert(~isfile(spec_path), 'Corrupted spectrum file should be automatically removed');

    % Recomputing should work cleanly now that the corrupt file was removed
    [spec_recovered, ~] = acbeam.results.spectrum(csm_file, cfg_offset);
    assert(~isempty(spec_recovered), 'Recomputation must succeed after corrupt file removal');
    fprintf('[PASS] Corrupt non-zero-byte spectrum file recovery verified successfully.\n');

    % 13. Test Incomplete CBF Safeguard in spectrum.m
    fprintf('Testing incomplete CBF safeguard in spectrum.m...\n');
    cbf_path_mod = fullfile(cbf_dir, acbeam.utils.filename(cfg, 'synthetic_run', 'CBF'));
    mf_inc = matfile(cbf_path_mod, 'Writable', true);
    original_latest = mf_inc.latestFreqIdx;
    mf_inc.latestFreqIdx = 0; % Mark as incomplete
    clear mf_inc;

    incomplete_caught = false;
    try
        acbeam.results.spectrum(csm_file, cfg);
    catch ME
        if contains(ME.identifier, 'incompleteCBF')
            incomplete_caught = true;
        end
    end
    assert(incomplete_caught, 'spectrum.m must reject extracting spectrum from incomplete CBF file');
    fprintf('[PASS] Incomplete CBF safeguard in spectrum.m verified.\n');

    % Restore latestFreqIdx
    mf_inc = matfile(cbf_path_mod, 'Writable', true);
    mf_inc.latestFreqIdx = original_latest;
    clear mf_inc;

    % 14. Test All -Inf Corrupt Spectrum File Purge on load=true
    fprintf('Testing -Inf corrupt spectrum file purge on load=true...\n');
    spec_path_bad = fullfile(cbf_dir, acbeam.utils.filename(cfg, 'synthetic_run', 'CBF', prefix='Spec_'));
    bad_struct = load(spec_path_bad);
    bad_struct.spectrum(:) = -Inf;
    save(spec_path_bad, '-struct', 'bad_struct', '-v7');

    neginf_caught = false;
    try
        acbeam.results.spectrum(csm_file, cfg, load=true);
    catch ME
        if contains(ME.identifier, 'zeroSpectrum')
            neginf_caught = true;
        end
    end
    assert(neginf_caught, 'load=true must reject and delete all -Inf corrupt spectrum files');
    assert(~isfile(spec_path_bad), 'load=true must delete all -Inf corrupt spectrum file');
    fprintf('[PASS] -Inf corrupt spectrum file purge on load=true verified.\n');

    fprintf('\n=== ALL TESTS PASSED SUCCESSFULLY! ===\n');
end

function cleanup_test_dir(d)
    if exist(d, 'dir')
        try
            rmdir(d, 's');
        catch
        end
    end
end
