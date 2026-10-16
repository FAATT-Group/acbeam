function test_modular_algorithm_runner()
% TEST_MODULAR_ALGORITHM_RUNNER  Comprehensive validation suite for the modular
% CheckpointManager and AlgorithmRunner infrastructure in acbeam.
%
% Tests covered:
%   1. CheckpointManager unit tests (prepare, initStorage, writeBatch)
%   2. 0-byte corrupt file self-healing
%   3. Incomplete file without latestFreqIdx self-healing
%   4. Bit-exact resumption (startFrom='latestFreq') vs uninterrupted run
%   5. Redundant call idempotency on completed file
%   6. Single frequency (Nf = 1) 2D dimension handling
%   7. Numerical equivalence and backward compatibility with cbf API

    fprintf('=================================================================\n');
    fprintf('=== RUNNING test_modular_algorithm_runner VALIDATION SUITE   ===\n');
    fprintf('=================================================================\n\n');

    % Setup temporary scratch test directory
    test_dir = fullfile(tempdir, ['acbeam_modular_test_' char(matlab.lang.internal.uuid())]);
    if exist(test_dir, 'dir')
        rmdir(test_dir, 's');
    end
    mkdir(test_dir);
    cleanupObj = onCleanup(@() cleanup_dir(test_dir));

    %% Setup shared test geometry and configuration
    array_coords = [
         0.00,  0.00, 0;
         0.10,  0.00, 0;
        -0.10,  0.00, 0;
         0.00,  0.10, 0;
         0.00, -0.10, 0
    ];
    M = size(array_coords, 1);

    cfg = acbeam.config.default();
    cfg.freq.SampleRate = 51200;
    cfg.freq.nfft = 4096;
    Nf_test = 16;
    cfg.freq.fRange = [1000, 1000 + (Nf_test - 1) * cfg.freqResolution];
    cfg.mesh.Lx = 0.4;
    cfg.mesh.Ly = 0.4;
    cfg.mesh.gridx = 0.05;
    cfg.mesh.gridy = 0.05;
    cfg.mesh.z = 0.75;
    cfg.compute.use_gpu = false;
    cfg.proc.CSMCalculus = 0;
    cfg.proc.DiagonalRemove = 1;
    cfg.proc.CW = 1;

    mesh = acbeam.mesh.build(cfg);
    fvec = cfg.freqVector;
    assert(numel(fvec) == Nf_test, 'Test frequency count mismatch.');

    % Generate synthetic CSM
    rng(42);
    CSM_synth = zeros(M, M, Nf_test);
    for k = 1:Nf_test
        R = randn(M, M) + 1i * randn(M, M);
        CSM_synth(:, :, k) = R * R';
    end

    %% ------------------------------------------------------------------
    %% 1. Unit Test: CheckpointManager lifecycle
    %% ------------------------------------------------------------------
    fprintf('[TEST 1/7] Testing acbeam.internal.CheckpointManager unit lifecycle...\n');
    cp_test_file = fullfile(test_dir, 'cp_unit_test.mat');
    cpm = acbeam.internal.CheckpointManager(cp_test_file, 'firstFreq', 'TestCaller');

    [startFrom_1, k0_1] = cpm.prepare(Nf_test, 4);
    assert(isequal(startFrom_1, "firstFreq"), 'Expected startFrom to be firstFreq');
    assert(k0_1 == 1, 'Expected k0 to be 1 for fresh start');

    psf_dummy = ones(mesh.gridSize(1), mesh.gridSize(2), Nf_test);
    cpm.initStorage(mesh.gridSize(1), mesh.gridSize(2), Nf_test, fvec, mesh, cfg.mesh.z, psf_dummy);

    % Write first batch (freqs 1..4)
    b_batch1 = complex(randn(mesh.gridSize(1), mesh.gridSize(2), 4, 'single'));
    cpm.writeBatch(1, 4, b_batch1, Nf_test);
    assert(cpm.getLatestFreqIdx() == 4, 'LatestFreqIdx should be 4');

    % Create new manager pointing to same file with latestFreq
    clear cpm;
    cpm_res = acbeam.internal.CheckpointManager(cp_test_file, 'latestFreq', 'TestCaller');
    [startFrom_res, k0_res] = cpm_res.prepare(Nf_test, 4);
    assert(isequal(startFrom_res, "latestFreq"), 'Expected startFrom to be latestFreq');
    assert(k0_res == 5, sprintf('Expected k0 to be 5, got %d', k0_res));
    clear cpm_res;
    fprintf('  -> CheckpointManager unit lifecycle passed.\n');

    %% ------------------------------------------------------------------
    %% 2. Self-Healing: 0-byte file recovery
    %% ------------------------------------------------------------------
    fprintf('[TEST 2/7] Testing self-healing for 0-byte corrupt files...\n');
    [zero_file, zero_sub_dir] = setup_test_run(test_dir, 'zero_byte_run', cfg, CSM_synth);

    % Create empty 0-byte output file
    [~, zero_save_path] = acbeam.utils.filename(cfg, 'zero_byte_run', 'CBF', dirpath=fullfile(zero_sub_dir, 'CBF'));
    mkdir(fullfile(zero_sub_dir, 'CBF'));
    fid = fopen(zero_save_path, 'w');
    fclose(fid);
    d = dir(zero_save_path);
    assert(d.bytes == 0, 'Target file should be 0 bytes for this test');

    % Running cbf should detect 0-byte, remove it, recompute from scratch
    warnState = warning('off', 'all');
    acbeam.algorithms.cbf(zero_file, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    warning(warnState);

    assert(exist(zero_save_path, 'file') == 2, 'File should be successfully generated');
    zero_res = load(zero_save_path);
    assert(zero_res.latestFreqIdx == Nf_test, 'latestFreqIdx should equal Nf_test');
    assert(isequal(size(zero_res.b), [mesh.gridSize(1), mesh.gridSize(2), Nf_test]), 'Size mismatch for b');
    fprintf('  -> 0-byte self-healing passed.\n');

    %% ------------------------------------------------------------------
    %% 3. Self-Healing: Incomplete file without latestFreqIdx
    %% ------------------------------------------------------------------
    fprintf('[TEST 3/7] Testing self-healing for corrupt file without latestFreqIdx...\n');
    [noidx_file, noidx_sub_dir] = setup_test_run(test_dir, 'noidx_run', cfg, CSM_synth);

    [~, noidx_save_path] = acbeam.utils.filename(cfg, 'noidx_run', 'CBF', dirpath=fullfile(noidx_sub_dir, 'CBF'));
    mkdir(fullfile(noidx_sub_dir, 'CBF'));
    % Save a MAT-file with arbitrary variable but no latestFreqIdx
    dummy_var = 123;
    save(noidx_save_path, 'dummy_var', '-v7.3');

    warnState = warning('off', 'all');
    acbeam.algorithms.cbf(noidx_file, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    warning(warnState);

    assert(exist(noidx_save_path, 'file') == 2, 'File should be recreated');
    noidx_res = load(noidx_save_path);
    assert(isfield(noidx_res, 'latestFreqIdx') && noidx_res.latestFreqIdx == Nf_test, ...
        'Recreated file must contain latestFreqIdx == Nf_test');
    fprintf('  -> Corrupt file without latestFreqIdx self-healing passed.\n');

    %% ------------------------------------------------------------------
    %% 4. Bit-Exact Resumption (latestFreq) vs Uninterrupted Run
    %% ------------------------------------------------------------------
    fprintf('[TEST 4/7] Testing bit-exact resumption (startFrom=latestFreq)...\n');
    % Run uninterrupted baseline
    [unint_file, unint_sub_dir] = setup_test_run(test_dir, 'unint_run', cfg, CSM_synth);

    acbeam.algorithms.cbf(unint_file, array_coords, mesh, cfg, saveBatch=4, startFrom='firstFreq');
    [~, unint_save_path] = acbeam.utils.filename(cfg, 'unint_run', 'CBF', dirpath=fullfile(unint_sub_dir, 'CBF'));
    unint_res = load(unint_save_path);

    % Setup partial run (only freqs 1..8 written)
    [res_file, res_sub_dir] = setup_test_run(test_dir, 'resumed_run', cfg, CSM_synth);

    [~, res_save_path] = acbeam.utils.filename(cfg, 'resumed_run', 'CBF', dirpath=fullfile(res_sub_dir, 'CBF'));
    mkdir(fullfile(res_sub_dir, 'CBF'));

    mf_partial = matfile(res_save_path, 'Writable', true);
    mf_partial.b = complex(zeros(mesh.gridSize(1), mesh.gridSize(2), Nf_test, 'single'));
    mf_partial.b(:, :, 1:8) = unint_res.b(:, :, 1:8);
    mf_partial.fvec = unint_res.fvec;
    mf_partial.mesh = unint_res.mesh;
    mf_partial.z = unint_res.z;
    mf_partial.PSF = unint_res.PSF;
    mf_partial.latestFreqIdx = 8;
    clear mf_partial;

    % Resume run from batch 2
    acbeam.algorithms.cbf(res_file, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    res_completed = load(res_save_path);

    diff_res = max(abs(unint_res.b - res_completed.b), [], 'all');
    assert(diff_res == 0, sprintf('Resumption discrepancy detected: max diff = %e', diff_res));
    assert(res_completed.latestFreqIdx == Nf_test, 'latestFreqIdx must equal Nf_test');
    fprintf('  -> Bit-exact resumption verified: max diff = 0.\n');

    %% ------------------------------------------------------------------
    %% 5. Redundant Call Idempotency
    %% ------------------------------------------------------------------
    fprintf('[TEST 5/7] Testing idempotency on completed runs...\n');
    % Calling again with latestFreq should do nothing and return immediately
    acbeam.algorithms.cbf(res_file, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    res_idempotent = load(res_save_path);
    assert(isequal(res_completed.b, res_idempotent.b), 'Completed file changed on idempotent call');
    fprintf('  -> Idempotency on completed run verified.\n');

    %% ------------------------------------------------------------------
    %% 6. Single Frequency (Nf = 1) 2D Dimension Handling
    %% ------------------------------------------------------------------
    fprintf('[TEST 6/7] Testing Nf = 1 single frequency 2D output handling...\n');
    cfg_1f = cfg;
    cfg_1f.freq.fRange = [1000 1000];
    mesh_1f = acbeam.mesh.build(cfg_1f);

    [csm_1f_file, csm_1f_sub_dir] = setup_test_run(test_dir, 'single_freq_run', cfg_1f, CSM_synth(:, :, 1));

    acbeam.algorithms.cbf(csm_1f_file, array_coords, mesh_1f, cfg_1f, saveBatch=64);
    [~, path_1f] = acbeam.utils.filename(cfg_1f, 'single_freq_run', 'CBF', dirpath=fullfile(csm_1f_sub_dir, 'CBF'));
    res_1f = load(path_1f);
    assert(isequal(size(res_1f.b), mesh_1f.gridSize), ...
        sprintf('Expected 2D size [%d, %d], got %s', mesh_1f.gridSize(1), mesh_1f.gridSize(2), mat2str(size(res_1f.b))));
    assert(res_1f.latestFreqIdx == 1, 'latestFreqIdx must be 1 for single frequency');
    fprintf('  -> Single frequency 2D dimension handling passed.\n');

    %% ------------------------------------------------------------------
    %% 7. GPU vs CPU Numerical Consistency & Legacy Signatures
    %% ------------------------------------------------------------------
    fprintf('[TEST 7/7] Testing positional signatures and GPU execution (if available)...\n');
    % Test raw data positional signature: cbf(run_file, data, array, mesh, cfg)
    % When cfg.proc.CSMCalculus = 0, data is ignored and existing CSM loaded
    acbeam.algorithms.cbf(unint_file, randn(100, M), array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');

    % Test Name-Value data signature: cbf(run_file, array, mesh, cfg, data=...)
    acbeam.algorithms.cbf(unint_file, array_coords, mesh, cfg, data=randn(100, M), saveBatch=4, startFrom='latestFreq');

    % Test GPU if available
    gpu_avail = false;
    try
        gpuDevice(1);
        gpu_avail = true;
    catch
    end

    if gpu_avail
        cfg_gpu = cfg;
        cfg_gpu.compute.use_gpu = true;

        [gpu_file, gpu_sub_dir] = setup_test_run(test_dir, 'gpu_run', cfg_gpu, CSM_synth);

        acbeam.algorithms.cbf(gpu_file, array_coords, mesh, cfg_gpu, saveBatch=4, startFrom='firstFreq');
        [~, gpu_path] = acbeam.utils.filename(cfg_gpu, 'gpu_run', 'CBF', dirpath=fullfile(gpu_sub_dir, 'CBF'));
        gpu_res = load(gpu_path);

        diff_gpu = max(abs(unint_res.b - gpu_res.b), [], 'all');
        assert(diff_gpu < 1e-6, sprintf('GPU vs CPU diff too high: %e', diff_gpu));
        fprintf('  -> GPU execution matches CPU within %e.\n', diff_gpu);
    else
        fprintf('  -> GPU not available on this device; GPU test skipped safely.\n');
    end

    fprintf('\n=================================================================\n');
    fprintf('=== ALL 7 MODULAR ALGORITHM RUNNER TESTS PASSED!              ===\n');
    fprintf('=================================================================\n');
end

function [run_mat, run_dir] = setup_test_run(test_dir, run_name, cfg, CSM_data)
    run_mat = fullfile(test_dir, [run_name '.mat']);
    run_dir = fullfile(test_dir, run_name);
    if ~exist(run_dir, 'dir')
        mkdir(run_dir);
    end
    CSM = CSM_data;
    save(run_mat, 'CSM');
    csm_name = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', cfg.freq.SampleRate, cfg.freq.BlockOverlap, run_name);
    save(fullfile(run_dir, csm_name), 'CSM', '-v7.3');
end

function cleanup_dir(d)
    if exist(d, 'dir')
        try
            rmdir(d, 's');
        catch
        end
    end
end
