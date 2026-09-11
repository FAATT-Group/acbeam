%% Test Smart Filename Manager and Backward Compatibility in acbeam
function test_smart_naming()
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
    expected_spec = 'Spec_CBF_51k_ov75_L1.500_0.475_d0.040_0.040_C0.00_0.00_z0.495.mat';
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
