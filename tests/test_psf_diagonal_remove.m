function test_psf_diagonal_remove()
% TEST_PSF_DIAGONAL_REMOVE  ROI spectrum with cfg.proc.PSFDiagonalRemove.
%
% A point source at the scan-plane centre plus uncorrelated microphone
% noise is beamformed with diagonal removal. With the stored full-CSM PSF
% the ROI spectrum deviates from the source level. With the PSF computed
% with the same steering vectors and diagonal removal it must recover the
% source level.

    fprintf('=== RUNNING test_psf_diagonal_remove ===\n');
    tmp = fullfile(tempdir, ['acbeam_psfdr_' char(matlab.lang.internal.uuid())]);
    mkdir(tmp);
    cleanupObj = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>

    k = (0:23)';
    array = [0.3 * sqrt((k + 0.5) / 24) .* [cos(k * 2.4) sin(k * 2.4)], zeros(24, 1)];
    M = size(array, 1);

    cfg = acbeam.config();
    cfg.freq.SampleRate = 51200; cfg.freq.nfft = 1024; cfg.freq.fRange = [1000 8000];
    cfg.mesh.Lx = 0.6; cfg.mesh.Ly = 0.6; cfg.mesh.gridx = 0.01; cfg.mesh.gridy = 0.01;
    cfg.mesh.z = 0.6; cfg.mesh.forceIncludeCenter = true;
    cfg.roi.Rx = 0.3; cfg.roi.Ry = 0.3;
    cfg.proc.CSMCalculus = 0; cfg.proc.DiagonalRemove = 1; cfg.proc.HardWall = 0;
    cfg.compute.use_gpu = false;
    fvec = cfg.freqVector;
    mesh = acbeam.mesh.build(cfg);

    [C, ref] = acbeam.synthetic.line(array, [0 0 0.6], [0 1e-9 0.6], fvec, numSources=1);
    C = C + eye(M);                                   % noise at the source level
    runFile = fullfile(tmp, 'point.mat');
    acbeam.synthetic.save(runFile, C, cfg);
    acbeam.algorithms.cbf(runFile, array, mesh, cfg);

    cfg.proc.PSFDiagonalRemove = false;
    e0 = acbeam.results.spectrum(runFile, cfg) - ref(:);       % legacy (default)
    cfg.proc.PSFlegacy = false;
    cfg.proc.PSFDiagonalRemove = true;
    e1 = acbeam.results.spectrum(runFile, cfg) - ref(:);
    eM = acbeam.results.spectrum(runFile, cfg, array=array) - ref(:);

    fprintf('  full-CSM PSF: error %+.2f to %+.2f dB\n', min(e0), max(e0));
    fprintf('  PSF with DR : error %+.2f to %+.2f dB\n', min(e1), max(e1));
    assert(max(abs(e0)) > 1, 'test_psf_diagonal_remove:bias', ...
        'Expected a bias with the full-CSM PSF.');
    assert(max(abs(e1)) < 0.05, 'test_psf_diagonal_remove:exact', ...
        'Point source not recovered with PSF diagonal removal (%.3f dB).', max(abs(e1)));
    assert(max(abs(eM - e1)) < 1e-10, 'test_psf_diagonal_remove:array', ...
        'array option and metadata give different results.');
    files = dir(fullfile(tmp, 'point', 'CBF', 'Spec_*psfDR*.mat'));
    assert(~isempty(files), 'test_psf_diagonal_remove:name', 'psfDR tag missing in file name.');
    fprintf('=== test_psf_diagonal_remove PASSED ===\n');
end
