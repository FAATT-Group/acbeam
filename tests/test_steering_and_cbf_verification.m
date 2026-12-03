function tests = test_steering_and_cbf_verification
    tests = functiontests(localfunctions);
end

function test_main(testCase)
    fprintf('=== RUNNING test_steering_and_cbf_verification ===\n');

    %% 1. Setup basic geometry and configuration
    array_file = fullfile(fileparts(mfilename('fullpath')), '..', 'examples', 'steering', 'array_circular_0p71m_0p00m_35mics_6rings.txt');
    if ~isfile(array_file)
        array_coords = [
            0.00, 0.00, 0;
            0.10, 0.00, 0;
            -0.10, 0.00, 0;
            0.00, 0.10, 0;
            0.00, -0.10, 0
        ];
    else
        opt = detectImportOptions(array_file);
        array_coords = readmatrix(array_file, opt);
    end

    cfg = acbeam.config.default();
    cfg.freq.SampleRate = 51200;
    cfg.freq.nfft = 4096;
    cfg.freq.fRange = [500 2500];
    cfg.mesh.Lx = 0.5;
    cfg.mesh.Ly = 0.5;
    cfg.mesh.gridx = 0.05;
    cfg.mesh.gridy = 0.05;
    cfg.mesh.z = 0.75;
    cfg.compute.use_gpu = false;

    mesh = acbeam.mesh.build(cfg);
    fvec = cfg.freqVector;
    Nf   = numel(fvec);
    M    = size(array_coords, 1);

    fprintf('Array: %d microphones, Mesh: %d grid points, Frequencies: %d\n', M, numel(mesh.X), Nf);

    %% 2. Verify acbeam.steering.monopole
    fprintf('Testing acbeam.steering.monopole subsets and backward compatibility...\n');
    h_full_cpu = acbeam.steering.monopole(array_coords, mesh, cfg);
    assert(isequal(size(h_full_cpu), [M, numel(mesh.X), Nf]), 'Full steering tensor dimension mismatch');

    % Test subset frequency
    sub_idx = 10:25;
    h_sub_cpu = acbeam.steering.monopole(array_coords, mesh, cfg, frequency=fvec(sub_idx));
    diff_sub = max(abs(h_sub_cpu - h_full_cpu(:, :, sub_idx)), [], 'all');
    assert(diff_sub == 0, sprintf('Steering vector subset mismatch: diff=%e', diff_sub));
    fprintf('  [PASS] CPU frequency subset exact match (diff = 0).\n');

    % Test scalar frequency
    scalar_idx = 15;
    h_scalar_cpu = acbeam.steering.monopole(array_coords, mesh, cfg, frequency=fvec(scalar_idx));
    diff_scalar = max(abs(h_scalar_cpu - h_full_cpu(:, :, scalar_idx)), [], 'all');
    assert(diff_scalar == 0, sprintf('Steering vector scalar mismatch: diff=%e', diff_scalar));
    fprintf('  [PASS] CPU scalar frequency exact match (diff = 0).\n');

    % Test unnormalized
    h_unnorm_full = acbeam.steering.monopole(array_coords, mesh, cfg, normalized=false);
    h_unnorm_sub  = acbeam.steering.monopole(array_coords, mesh, cfg, frequency=fvec(sub_idx), normalized=false);
    diff_unnorm = max(abs(h_unnorm_sub - h_unnorm_full(:, :, sub_idx)), [], 'all');
    assert(diff_unnorm == 0, sprintf('Unnormalized subset mismatch: diff=%e', diff_unnorm));
    fprintf('  [PASS] CPU unnormalized subset exact match (diff = 0).\n');

    % Test GPU if available
    gpu_available = false;
    try
        gpuDevice(1);
        gpu_available = true;
    catch
        fprintf('  [SKIP] GPU unavailable for steering GPU verification.\n');
    end

    if gpu_available
        cfg_gpu = cfg;
        cfg_gpu.compute.use_gpu = true;

        h_full_gpu = gather(acbeam.steering.monopole(array_coords, mesh, cfg_gpu, verbose=false));
        diff_gpu_cpu = max(abs(h_full_gpu - h_full_cpu), [], 'all');
        assert(diff_gpu_cpu < 1e-14, sprintf('GPU vs CPU steering difference too high: %e', diff_gpu_cpu));
        fprintf('  [PASS] GPU vs CPU steering agreement: %e\n', diff_gpu_cpu);

        h_sub_gpu = gather(acbeam.steering.monopole(array_coords, mesh, cfg_gpu, frequency=fvec(sub_idx), verbose=false));
        diff_gpu_sub = max(abs(h_sub_gpu - h_sub_cpu), [], 'all');
        assert(diff_gpu_sub < 1e-14, sprintf('GPU subset vs CPU subset difference: %e', diff_gpu_sub));
        fprintf('  [PASS] GPU subset vs CPU subset agreement: %e\n', diff_gpu_sub);
    end

    %% 3. Verify CBF End-to-End, CPU vs GPU, and Resumption
    fprintf('Testing CBF End-to-End and resumption...\n');
    test_dir = fullfile(tempdir, 'acbeam_test_verification_suite');
    if exist(test_dir, 'dir'), rmdir(test_dir, 's'); end
    mkdir(test_dir);
    cleanupObj = onCleanup(@() cleanup_test_dir(test_dir));

    % Generate synthetic CSM for 17 frequencies
    Nf_test = 17;
    cfg_cbf = cfg;
    cfg_cbf.freq.fRange = [1000 1000 + (Nf_test - 1) * cfg.freqResolution];
    fvec_test = cfg_cbf.freqVector;
    assert(numel(fvec_test) == Nf_test, 'Test frequency count mismatch');

    rng(123);
    CSM_data = zeros(M, M, Nf_test);
    for k = 1:Nf_test
        rand_mat = randn(M, M) + 1i * randn(M, M);
        CSM_data(:, :, k) = rand_mat * rand_mat';
    end

    csm_file = fullfile(test_dir, 'test_cbf_run.mat');
    csm_dir  = fullfile(test_dir, 'test_cbf_run');
    mkdir(csm_dir);
    CSM = CSM_data;
    save(fullfile(csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_run.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)), 'CSM', '-v7.3');
    save(csm_file, 'CSM');

    % 3a. Uninterrupted CPU run with saveBatch = 4
    cfg_cbf.proc.CSMCalculus = 0;
    cfg_cbf.proc.DiagonalRemove = 1;
    cfg_cbf.proc.CW = 1;
    cfg_cbf.compute.use_gpu = false;

    acbeam.algorithms.cbf(csm_file, array_coords, mesh, cfg_cbf, saveBatch=4);
    cbf_dir = fullfile(csm_dir, 'CBF');
    cbf_fn  = acbeam.utils.filename(cfg_cbf, 'test_cbf_run', 'CBF');
    full_cbf_path = fullfile(cbf_dir, cbf_fn);
    cbf_full = load(full_cbf_path);

    assert(isequal(size(cbf_full.b), [mesh.gridSize(1), mesh.gridSize(2), Nf_test]), 'Output b tensor size mismatch');
    assert(cbf_full.latestFreqIdx == Nf_test, 'latestFreqIdx must equal Nf_test upon full completion');
    fprintf('  [PASS] Uninterrupted CPU CBF completed with batch=4, latestFreqIdx=%d.\n', cbf_full.latestFreqIdx);

    % 3b. Verify resumption from interrupted run
    % Simulate interruption after batch 2 (freqs 1-8 written, latestFreqIdx = 8)
    resumed_csm_file = fullfile(test_dir, 'test_cbf_resumed.mat');
    resumed_csm_dir  = fullfile(test_dir, 'test_cbf_resumed');
    mkdir(resumed_csm_dir);
    copyfile(fullfile(csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_run.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)), ...
             fullfile(resumed_csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_resumed.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)));
    copyfile(csm_file, resumed_csm_file);

    resumed_cbf_dir = fullfile(resumed_csm_dir, 'CBF');
    mkdir(resumed_cbf_dir);
    resumed_cbf_path = fullfile(resumed_cbf_dir, acbeam.utils.filename(cfg_cbf, 'test_cbf_resumed', 'CBF'));

    mf_res = matfile(resumed_cbf_path, 'Writable', true);
    mf_res.b = complex(zeros(mesh.gridSize(1), mesh.gridSize(2), Nf_test, 'single'));
    mf_res.b(:, :, 1:8) = cbf_full.b(:, :, 1:8);
    mf_res.fvec = cbf_full.fvec;
    mf_res.mesh = cbf_full.mesh;
    mf_res.z = cbf_full.z;
    mf_res.PSF = cbf_full.PSF;
    mf_res.latestFreqIdx = 8; % Interrupted at batch 2

    % Resume with saveBatch = 4
    acbeam.algorithms.cbf(resumed_csm_file, array_coords, mesh, cfg_cbf, saveBatch=4, startFrom='latestFreq');
    cbf_resumed = load(resumed_cbf_path);

    diff_resume = max(abs(cbf_full.b - cbf_resumed.b), [], 'all');
    assert(diff_resume == 0, sprintf('Resumed run does not match uninterrupted run: diff=%e', diff_resume));
    assert(cbf_resumed.latestFreqIdx == Nf_test, 'Resumed latestFreqIdx must equal Nf_test');
    fprintf('  [PASS] Resumption from batch 2: Exact match with uninterrupted run (diff = 0).\n');

    % 3c. Verify idempotency when already completed
    acbeam.algorithms.cbf(resumed_csm_file, array_coords, mesh, cfg_cbf, saveBatch=4, startFrom='latestFreq');
    cbf_completed = load(resumed_cbf_path);
    assert(isequal(cbf_resumed.b, cbf_completed.b), 'Completed run must remain unchanged on redundant call');
    fprintf('  [PASS] Redundant call on completed run is idempotent and safe.\n');

    % 3d. Single frequency test (Nf = 1)
    cfg_1f = cfg_cbf;
    cfg_1f.freq.fRange = [1000 1000];
    mesh_1f = acbeam.mesh.build(cfg_1f);
    csm_1f_file = fullfile(test_dir, 'test_cbf_1f.mat');
    csm_1f_dir  = fullfile(test_dir, 'test_cbf_1f');
    mkdir(csm_1f_dir);
    CSM = CSM_data(:, :, 1);
    save(fullfile(csm_1f_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_1f.mat', cfg_1f.freq.SampleRate, cfg_1f.freq.BlockOverlap)), 'CSM', '-v7.3');
    save(csm_1f_file, 'CSM');

    acbeam.algorithms.cbf(csm_1f_file, array_coords, mesh_1f, cfg_1f);
    cbf_1f_path = fullfile(csm_1f_dir, 'CBF', acbeam.utils.filename(cfg_1f, 'test_cbf_1f', 'CBF'));
    cbf_1f = load(cbf_1f_path);
    assert(isequal(size(cbf_1f.b), mesh_1f.gridSize), 'Nf=1 must produce 2D [Ny x Nx] output b');
    fprintf('  [PASS] Nf=1 single frequency execution verified.\n');

    % 3e. GPU CBF run and comparison with CPU
    if gpu_available
        cfg_gpu_cbf = cfg_cbf;
        cfg_gpu_cbf.compute.use_gpu = true;

        gpu_csm_file = fullfile(test_dir, 'test_cbf_gpu.mat');
        gpu_csm_dir  = fullfile(test_dir, 'test_cbf_gpu');
        mkdir(gpu_csm_dir);
        copyfile(fullfile(csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_run.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)), ...
                 fullfile(gpu_csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_gpu.mat', cfg_gpu_cbf.freq.SampleRate, cfg_gpu_cbf.freq.BlockOverlap)));
        copyfile(csm_file, gpu_csm_file);

        acbeam.algorithms.cbf(gpu_csm_file, array_coords, mesh, cfg_gpu_cbf, saveBatch=4);
        cbf_gpu_path = fullfile(gpu_csm_dir, 'CBF', acbeam.utils.filename(cfg_gpu_cbf, 'test_cbf_gpu', 'CBF'));
        cbf_gpu = load(cbf_gpu_path);

        diff_cbf_gpu = max(abs(cbf_full.b - cbf_gpu.b), [], 'all');
        assert(diff_cbf_gpu < 1e-6, sprintf('GPU CBF diff too large: %e', diff_cbf_gpu));
        fprintf('  [PASS] GPU CBF matches CPU CBF within %e.\n', diff_cbf_gpu);
    end

    % 3f. Corrupt file recovery under startFrom = 'latestFreq'
    fprintf('Testing corrupt file recovery under startFrom = latestFreq...\n');
    corrupt_csm_file = fullfile(test_dir, 'test_cbf_corrupt_rec.mat');
    corrupt_csm_dir  = fullfile(test_dir, 'test_cbf_corrupt_rec');
    mkdir(corrupt_csm_dir);
    copyfile(fullfile(csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_run.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)), ...
             fullfile(corrupt_csm_dir, sprintf('CSM_%dHz_Overlap_%.2f_test_cbf_corrupt_rec.mat', cfg_cbf.freq.SampleRate, cfg_cbf.freq.BlockOverlap)));
    copyfile(csm_file, corrupt_csm_file);

    corrupt_cbf_dir = fullfile(corrupt_csm_dir, 'CBF');
    mkdir(corrupt_cbf_dir);
    corrupt_cbf_path = fullfile(corrupt_cbf_dir, acbeam.utils.filename(cfg_cbf, 'test_cbf_corrupt_rec', 'CBF'));
    fid = fopen(corrupt_cbf_path, 'w');
    fwrite(fid, uint8(1:200));
    fclose(fid);

    acbeam.algorithms.cbf(corrupt_csm_file, array_coords, mesh, cfg_cbf, saveBatch=4, startFrom='latestFreq');
    cbf_rec = load(corrupt_cbf_path);
    assert(cbf_rec.latestFreqIdx == Nf_test, 'Corrupt file under latestFreq was not recomputed to completion');
    fprintf('  [PASS] Corrupted file recovery under startFrom = latestFreq verified.\n');

    % 3g. Corrupt file recovery under startFrom = 'firstFreq'
    fprintf('Testing corrupt file recovery under startFrom = firstFreq...\n');
    fid = fopen(corrupt_cbf_path, 'w');
    fwrite(fid, uint8(1:200));
    fclose(fid);

    acbeam.algorithms.cbf(corrupt_csm_file, array_coords, mesh, cfg_cbf, saveBatch=4, startFrom='firstFreq');
    cbf_rec_ff = load(corrupt_cbf_path);
    assert(cbf_rec_ff.latestFreqIdx == Nf_test, 'Corrupt file under firstFreq was not cleanly recomputed');
    fprintf('  [PASS] Corrupted file recovery under startFrom = firstFreq verified.\n');

    % 3h. Incomplete file with latestFreqIdx <= 0 recovery under latestFreq
    fprintf('Testing incomplete file with latestFreqIdx <= 0 recovery...\n');
    mf_zero = matfile(corrupt_cbf_path, 'Writable', true);
    mf_zero.latestFreqIdx = 0;
    clear mf_zero;

    acbeam.algorithms.cbf(corrupt_csm_file, array_coords, mesh, cfg_cbf, saveBatch=4, startFrom='latestFreq');
    cbf_rec_zero = load(corrupt_cbf_path);
    assert(cbf_rec_zero.latestFreqIdx == Nf_test, 'latestFreqIdx <= 0 was not purged and recomputed');
    fprintf('  [PASS] Incomplete file with latestFreqIdx <= 0 recovery verified.\n');

    %% 4. Original Problem Stress Test (Memory and Batching on Dense Grid)
    if gpu_available
        fprintf('Running dense grid stress test on GPU (18,281 points, 64 mics, saveBatch=64)...\n');
        cfg_dense = acbeam.config.default();
        cfg_dense.mesh.Lx = 1.8;
        cfg_dense.mesh.Ly = 0.99;
        cfg_dense.mesh.gridx = 0.01;
        cfg_dense.mesh.gridy = 0.01;
        cfg_dense.mesh.z = 0.5;
        cfg_dense.compute.use_gpu = true;
        mesh_dense = acbeam.mesh.build(cfg_dense);
        Ngrid_dense = numel(mesh_dense.X);
        fprintf('  Grid points: %d (Nx=%d, Ny=%d)\n', Ngrid_dense, mesh_dense.gridSize(2), mesh_dense.gridSize(1));

        % 64 microphones
        mics_64 = [cos(linspace(0, 2*pi, 65)'), sin(linspace(0, 2*pi, 65)'), zeros(65, 1)] * 0.4;
        mics_64 = mics_64(1:64, :);

        % Batch of 64 frequencies (representing 1 slice out of 3,201)
        f_batch = linspace(100, 5000, 64);

        t_stress = tic;
        H_batch = acbeam.steering.monopole(mics_64, mesh_dense, cfg_dense, frequency=f_batch, verbose=false);
        stress_time = toc(t_stress);

        assert(isequal(size(H_batch), [64, Ngrid_dense, 64]), 'Stress test batch dimensions mismatch');
        assert(isa(H_batch, 'gpuArray'), 'H_batch must be resident on GPU');
        fprintf('  [PASS] Dense batch [64 x %d x 64] generated on GPU in %.3f s without OOM.\n', Ngrid_dense, stress_time);
    end

    fprintf('\n=== ALL COMPREHENSIVE VERIFICATION TESTS PASSED SUCCESSFULLY! ===\n');
end

function cleanup_test_dir(d)
    if exist(d, 'dir')
        try
            rmdir(d, 's');
        catch
        end
    end
end
