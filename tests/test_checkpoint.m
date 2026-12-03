function test_checkpoint()
% TEST_CHECKPOINT  Validation suite for acbeam.io.Checkpoint and the
% algorithms built on it (cbf, dbf).
%
% Tests covered:
%    1. Checkpoint unit lifecycle (declare, prepare, init, write, reopen)
%    2. 0-byte file self-healing
%    3. File without latestFreqIdx self-healing
%    4. Legacy file (no meta) resumed bit-exactly
%    5. Interrupted new-format file resumed bit-exactly
%    6. Idempotency on a completed file
%    7. Parameter (meta) mismatch: recompute by default, error on request
%    8. Single frequency (Nf = 1) 2D output
%    9. Several outputs, 4D output with progressDim = 4, Nf = 1 on 4D
%   10. "final" mode: interrupted .partial discarded, atomic finalize
%   11. Positional signatures and GPU vs CPU (if a GPU is available)
%   12. DBF: kernel vs direct computation, resume, dipole_axis in meta
%   13. Uncompressed output (cfg.compute.compressOutput = false): same
%       data, uncompressed HDF5 datasets, bit-exact resume

    fprintf('=================================================================\n');
    fprintf('=== RUNNING test_checkpoint VALIDATION SUITE                  ===\n');
    fprintf('=================================================================\n\n');

    test_dir = fullfile(tempdir, ['acbeam_checkpoint_test_' char(matlab.lang.internal.uuid())]);
    mkdir(test_dir);
    cleanupObj = onCleanup(@() cleanup_dir(test_dir)); %#ok<NASGU>

    %% Shared geometry, configuration and synthetic CSM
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
    Nf = 16;
    cfg.freq.fRange = [1000, 1000 + (Nf - 1) * cfg.freqResolution];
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
    Ny = mesh.gridSize(1);
    Nx = mesh.gridSize(2);
    assert(numel(fvec) == Nf, 'Test frequency count mismatch.');

    rng(42);
    CSM_synth = zeros(M, M, Nf);
    for k = 1:Nf
        R = randn(M, M) + 1i * randn(M, M);
        CSM_synth(:, :, k) = R * R';
    end
    meta = acbeam.io.Checkpoint.buildMeta("CBF", cfg, array_coords, mesh);

    %% 1. Unit lifecycle
    fprintf('[TEST 1/13] Checkpoint unit lifecycle...\n');
    f1 = fullfile(test_dir, 'unit.mat');
    ck = acbeam.io.Checkpoint(f1, caller="Test", meta=meta);
    ck.declare("b", [Ny Nx Nf], class="single", complex=true, progressDim=3);
    k0 = ck.prepare(Nf);
    assert(k0 == 1 && ck.isFresh && ~ck.isDone, 'Fresh run expected.');
    ck.init(fvec=fvec, mesh=mesh, z=cfg.mesh.z, PSF=ones(Ny, Nx, Nf));
    b1 = complex(randn(Ny, Nx, 4, 'single'));
    ck.write(1:4, b=b1);
    clear ck
    ck = acbeam.io.Checkpoint(f1, startFrom="latestFreq", caller="Test", meta=meta);
    ck.declare("b", [Ny Nx Nf]);
    k0 = ck.prepare(Nf);
    assert(k0 == 5 && ~ck.isFresh, 'Expected k0 = 5 on resume, got %d.', k0);
    S = load(f1);
    assert(isequal(S.b(:, :, 1:4), b1) && S.meta.schema == 1 && S.meta.method == "CBF", 'Stored content mismatch.');
    clear ck
    fprintf('  -> passed.\n');

    %% 2. 0-byte file
    fprintf('[TEST 2/13] 0-byte file self-healing...\n');
    [run2, p2] = setup_test_run(test_dir, 'zero_byte_run', cfg, CSM_synth, "CBF");
    fclose(fopen(p2, 'w'));
    quiet(@() acbeam.algorithms.cbf(run2, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq'));
    S = load(p2);
    assert(S.latestFreqIdx == Nf && isequal(size(S.b), [Ny Nx Nf]), '0-byte recovery failed.');
    fprintf('  -> passed.\n');

    %% 3. File without latestFreqIdx
    fprintf('[TEST 3/13] File without latestFreqIdx...\n');
    [run3, p3] = setup_test_run(test_dir, 'noidx_run', cfg, CSM_synth, "CBF");
    dummy_var = 123; save(p3, 'dummy_var', '-v7.3');
    quiet(@() acbeam.algorithms.cbf(run3, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq'));
    S = load(p3);
    assert(S.latestFreqIdx == Nf && isfield(S, 'meta'), 'Recovery of file without latestFreqIdx failed.');
    fprintf('  -> passed.\n');

    %% Reference uninterrupted run
    [runRef, pRef] = setup_test_run(test_dir, 'ref_run', cfg, CSM_synth, "CBF");
    acbeam.algorithms.cbf(runRef, array_coords, mesh, cfg, saveBatch=4, startFrom='firstFreq');
    Ref = load(pRef);

    %% 4. Legacy partial file (no meta)
    fprintf('[TEST 4/13] Legacy file without meta resumed bit-exactly...\n');
    [run4, p4] = setup_test_run(test_dir, 'legacy_run', cfg, CSM_synth, "CBF");
    mf = matfile(p4, 'Writable', true);
    mf.b = complex(zeros(Ny, Nx, Nf, 'single'));
    mf.b(:, :, 1:8) = Ref.b(:, :, 1:8);
    mf.fvec = Ref.fvec; mf.mesh = Ref.mesh; mf.z = Ref.z; mf.PSF = Ref.PSF;
    mf.latestFreqIdx = 8;
    clear mf
    acbeam.algorithms.cbf(run4, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    S = load(p4);
    assert(isequal(S.b, Ref.b) && S.latestFreqIdx == Nf, 'Legacy resume is not bit-exact.');
    fprintf('  -> passed.\n');

    %% 5. Interrupted new-format file
    fprintf('[TEST 5/13] Interrupted new-format file resumed bit-exactly...\n');
    [run5, p5] = setup_test_run(test_dir, 'resume_run', cfg, CSM_synth, "CBF");
    copyfile(pRef, p5);
    mf = matfile(p5, 'Writable', true);
    mf.b(:, :, 9:Nf) = complex(zeros(Ny, Nx, Nf - 8, 'single'));
    mf.latestFreqIdx = 8;
    clear mf
    acbeam.algorithms.cbf(run5, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    S = load(p5);
    assert(isequal(S.b, Ref.b) && S.latestFreqIdx == Nf, 'New-format resume is not bit-exact.');
    fprintf('  -> passed.\n');

    %% 6. Idempotency
    fprintf('[TEST 6/13] Idempotency on a completed file...\n');
    d0 = dir(p5);
    acbeam.algorithms.cbf(run5, array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    d1 = dir(p5);
    assert(d0.datenum == d1.datenum && isequal(loadB(p5), Ref.b), 'Completed file was modified.');
    fprintf('  -> passed.\n');

    %% 7. Meta mismatch
    fprintf('[TEST 7/13] Parameter mismatch handling...\n');
    cfgNoCW = cfg; cfgNoCW.proc.CW = 0;
    [runFresh, pFresh] = setup_test_run(test_dir, 'nocw_ref', cfgNoCW, CSM_synth, "CBF");
    acbeam.algorithms.cbf(runFresh, array_coords, mesh, cfgNoCW, saveBatch=4);
    RefNoCW = load(pFresh);
    lastwarn('');
    acbeam.algorithms.cbf(run5, array_coords, mesh, cfgNoCW, saveBatch=4, startFrom='latestFreq');
    [~, wid] = lastwarn;
    assert(strcmp(wid, 'acbeam:io:Checkpoint:metaMismatch'), 'Mismatch warning expected.');
    S = load(p5);
    assert(isequal(S.b, RefNoCW.b), 'Mismatched file was not recomputed with the new parameters.');
    ck = acbeam.io.Checkpoint(p5, startFrom="latestFreq", meta=meta, onMismatch="error");
    ck.declare("b", [Ny Nx Nf]);
    try
        ck.prepare(Nf);
        error('test:noError', 'onMismatch="error" did not raise.');
    catch ME
        assert(strcmp(ME.identifier, 'acbeam:io:Checkpoint:metaMismatch'), 'Unexpected error: %s', ME.message);
    end
    assert(isfile(p5), 'onMismatch="error" must not delete the file.');
    fprintf('  -> passed.\n');

    %% 8. Nf = 1
    fprintf('[TEST 8/13] Single frequency 2D output...\n');
    cfg1 = cfg; cfg1.freq.fRange = [1000 1000];
    mesh1 = acbeam.mesh.build(cfg1);
    [run8, p8] = setup_test_run(test_dir, 'single_freq_run', cfg1, CSM_synth(:, :, 1), "CBF");
    acbeam.algorithms.cbf(run8, array_coords, mesh1, cfg1, saveBatch=64);
    S = load(p8);
    assert(isequal(size(S.b), mesh1.gridSize) && S.latestFreqIdx == 1, 'Nf = 1 output wrong.');
    acbeam.algorithms.cbf(run8, array_coords, mesh1, cfg1, startFrom='latestFreq');
    fprintf('  -> passed.\n');

    %% 9. Several outputs, 4D
    fprintf('[TEST 9/13] Several outputs and 4D progressDim...\n');
    for nfT = [Nf 1]
        f9 = fullfile(test_dir, sprintf('multi_%d.mat', nfT));
        ck = acbeam.io.Checkpoint(f9, meta=meta);
        ck.declare("b", [Ny Nx nfT]);
        ck.declare("orientation", [Ny Nx 3 nfT], class="single", complex=false, progressDim=4);
        ck.prepare(nfT);
        ck.init(fvec=fvec(1:nfT));
        o = rand(Ny, Nx, 3, nfT, 'single');
        b = complex(rand(Ny, Nx, nfT, 'single'));
        ck.write(1:nfT, b=b, orientation=o);
        ck.finalize();
        S = load(f9);
        assert(isequal(S.orientation, o) && isequal(S.b, b), '4D output mismatch (Nf = %d).', nfT);
        ck = acbeam.io.Checkpoint(f9, startFrom="latestFreq", meta=meta);
        ck.declare("b", [Ny Nx nfT]);
        ck.declare("orientation", [Ny Nx 3 nfT], progressDim=4);
        ck.prepare(nfT);
        assert(ck.isDone, 'Completed multi-output file should be done.');
    end
    try
        ck = acbeam.io.Checkpoint(fullfile(test_dir, 'missing.mat'));
        ck.declare("b", [Ny Nx Nf]); ck.declare("o", [Ny Nx Nf]);
        ck.prepare(Nf); ck.init();
        ck.write(1:4, b=complex(zeros(Ny, Nx, 4, 'single')));
        error('test:noError', 'Missing output not detected.');
    catch ME
        assert(strcmp(ME.identifier, 'acbeam:io:Checkpoint:missingOutput'), 'Unexpected error: %s', ME.message);
    end
    fprintf('  -> passed.\n');

    %% 10. "final" mode
    fprintf('[TEST 10/13] "final" mode atomic write...\n');
    f10 = fullfile(test_dir, 'final.mat');
    ck = acbeam.io.Checkpoint(f10, mode="final", meta=meta);
    ck.declare("b", [Ny Nx Nf]);
    ck.prepare(Nf); ck.init(fvec=fvec);
    ck.write(1:8, b=Ref.b(:, :, 1:8));
    partial = ck.writePath;
    clear ck                                    % simulated interruption
    assert(isfile(partial) && ~isfile(f10), 'Interrupted final run must only leave the .partial file.');
    ck = acbeam.io.Checkpoint(f10, startFrom="latestFreq", mode="final", meta=meta);
    ck.declare("b", [Ny Nx Nf]);
    k0 = ck.prepare(Nf);
    assert(k0 == 1 && ck.isFresh && ~isfile(partial), 'Leftover .partial must be discarded.');
    ck.init(fvec=fvec);
    ck.write(1:Nf, b=Ref.b);
    ck.finalize();
    assert(isfile(f10) && ~isfile(partial) && isequal(loadB(f10), Ref.b), 'finalize() did not move the file.');
    fprintf('  -> passed.\n');

    %% 11. Signatures and GPU
    fprintf('[TEST 11/13] Positional signatures and GPU execution...\n');
    acbeam.algorithms.cbf(runRef, randn(100, M), array_coords, mesh, cfg, saveBatch=4, startFrom='latestFreq');
    acbeam.algorithms.cbf(runRef, array_coords, mesh, cfg, data=randn(100, M), saveBatch=4, startFrom='latestFreq');
    if canUseGPU()
        cfgG = cfg; cfgG.compute.use_gpu = true;
        [runG, pG] = setup_test_run(test_dir, 'gpu_run', cfgG, CSM_synth, "CBF");
        acbeam.algorithms.cbf(runG, array_coords, mesh, cfgG, saveBatch=4);
        dG = max(abs(Ref.b - loadB(pG)), [], 'all') / max(abs(Ref.b), [], 'all');
        assert(dG < 1e-6, 'GPU vs CPU relative difference too high: %e', dG);
        fprintf('  -> GPU matches CPU (rel. diff %.2e).\n', dG);
    else
        fprintf('  -> GPU not available; GPU comparison skipped.\n');
    end
    fprintf('  -> passed.\n');

    %% 12. DBF
    fprintf('[TEST 12/13] DBF with fixed orientation...\n');
    ax = [0; 0; 1];
    [runD, pD] = setup_test_run(test_dir, 'dbf_run', cfg, CSM_synth, "DBF");
    acbeam.algorithms.dbf(runD, array_coords, mesh, cfg, saveBatch=4, dipole_axis=ax);
    D = load(pD);
    H = acbeam.steering.dipole(array_coords, mesh, cfg, normalized=true, dipole_axis=ax, verbose=false);
    [C, H] = acbeam.csm.preprocess(CSM_synth, H, cfg);
    bDirect = single(reshape(sum(conj(H) .* pagemtimes(C, H), 1), Ny, Nx, []));
    dD = max(abs(D.b - bDirect), [], 'all') / max(abs(bDirect), [], 'all');
    assert(dD < 1e-6, 'DBF differs from direct computation: %e', dD);
    assert(isequal(D.dipole_axis, ax) && D.meta.method == "DBF", 'DBF metadata missing.');
    % resume
    mf = matfile(pD, 'Writable', true);
    mf.b(:, :, 5:Nf) = complex(zeros(Ny, Nx, Nf - 4, 'single'));
    mf.latestFreqIdx = 4;
    clear mf
    acbeam.algorithms.dbf(runD, array_coords, mesh, cfg, saveBatch=4, dipole_axis=ax, startFrom='latestFreq');
    assert(isequal(loadB(pD), D.b), 'DBF resume is not bit-exact.');
    % different axis must recompute
    quiet(@() acbeam.algorithms.dbf(runD, array_coords, mesh, cfg, saveBatch=4, dipole_axis=[1; 0; 0], startFrom='latestFreq'));
    D2 = load(pD);
    assert(isequal(D2.dipole_axis, [1; 0; 0]) && ~isequal(D2.b, D.b), 'Axis change did not trigger recomputation.');
    fprintf('  -> DBF matches direct computation (rel. diff %.2e), passed.\n', dD);

    %% 13. Uncompressed output
    fprintf('[TEST 13/13] Uncompressed output, bit-exact resume...\n');
    cfgU = cfg;
    cfgU.compute.compressOutput = false;
    [runU, pU] = setup_test_run(test_dir, 'uncompressed_run', cfgU, CSM_synth, "CBF");
    acbeam.algorithms.cbf(runU, array_coords, mesh, cfgU, saveBatch=4, startFrom='firstFreq');
    U = load(pU);
    assert(isequal(U.b, Ref.b) && isequal(U.PSF, Ref.PSF) && isequal(U.fvec, Ref.fvec) ...
        && U.latestFreqIdx == Nf, 'Uncompressed output differs from the compressed one.');
    assert(deflateLevel(pU, '/b') == 0 && deflateLevel(pU, '/PSF') == 0, ...
        'Datasets of the uncompressed output are compressed.');
    assert(deflateLevel(pRef, '/b') > 0, 'Default output is expected to be compressed.');
    mf = matfile(pU, 'Writable', true);
    mf.b(:, :, 9:Nf) = complex(zeros(Ny, Nx, Nf - 8, 'single'));
    mf.latestFreqIdx = 8;
    clear mf
    acbeam.algorithms.cbf(runU, array_coords, mesh, cfgU, saveBatch=4, startFrom='latestFreq');
    assert(isequal(loadB(pU), Ref.b), 'Uncompressed resume is not bit-exact.');
    assert(deflateLevel(pU, '/b') == 0, 'Resume compressed the uncompressed dataset.');
    fprintf('  -> passed.\n');

    fprintf('\n=================================================================\n');
    fprintf('=== ALL 13 CHECKPOINT TESTS PASSED                            ===\n');
    fprintf('=================================================================\n');
end

function [run_mat, save_path] = setup_test_run(test_dir, run_name, cfg, CSM, method)
    run_mat = fullfile(test_dir, [run_name '.mat']);
    run_dir = fullfile(test_dir, run_name);
    if ~exist(run_dir, 'dir'), mkdir(run_dir); end
    csm_name = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', cfg.freq.SampleRate, cfg.freq.BlockOverlap, run_name);
    save(fullfile(run_dir, csm_name), 'CSM', '-v7.3');
    save_path = acbeam.utils.outputPath(run_mat, method, cfg);
end

function lvl = deflateLevel(file, name)
    % Deflate level of a dataset of a v7.3 MAT-file (0 = stored uncompressed;
    % save -nocompression keeps the deflate filter with level 0).
    info = h5info(file, name);
    lvl = 0;
    for f = info.Filters(:).'
        if strcmpi(f.Name, 'deflate'), lvl = double(f.Data); end
    end
end

function b = loadB(f)
    S = load(f, 'b');
    b = S.b;
end

function quiet(fn)
    s = warning('off', 'all');
    c = onCleanup(@() warning(s));
    fn();
end

function cleanup_dir(d)
    if exist(d, 'dir')
        try, rmdir(d, 's'); catch, end
    end
end
