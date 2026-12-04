function test_psf_legacy()
% TEST_PSF_LEGACY  PSF normalization modes of acbeam.results.spectrum.
%
% 1. cfg.proc.PSFlegacy defaults to true, and the legacy spectrum is
%    exactly sum|b| / sum PSF_stored over the ROI (original methodology),
%    also when the field is absent from cfg.proc (older configurations).
% 2. PSFlegacy = true with PSFDiagonalRemove = true is rejected.
% 3. For a ROI centred on the mesh the ROI-centred PSF equals the legacy
%    one. For an offset ROI with a point source at its centre (no diagonal
%    removal) the ROI-centred PSF recovers the source level better than
%    the stored PSF, which is centred on the mesh.

    fprintf('=== RUNNING test_psf_legacy ===\n');
    tmp = fullfile(tempdir, ['acbeam_psflegacy_' char(matlab.lang.internal.uuid())]);
    mkdir(tmp);
    cleanupObj = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>

    k = (0:23)';
    array = [0.3 * sqrt((k + 0.5) / 24) .* [cos(k * 2.4) sin(k * 2.4)], zeros(24, 1)];

    cfg = acbeam.config();
    assert(cfg.proc.PSFlegacy == true, 'test_psf_legacy:default', 'PSFlegacy must default to true.');
    cfg.freq.SampleRate = 51200; cfg.freq.nfft = 1024; cfg.freq.fRange = [1000 8000];
    cfg.mesh.Lx = 0.8; cfg.mesh.Ly = 0.6; cfg.mesh.gridx = 0.01; cfg.mesh.gridy = 0.01;
    cfg.mesh.z = 0.6; cfg.mesh.forceIncludeCenter = true;
    cfg.roi.Rx = 0.2; cfg.roi.Ry = 0.2;
    cfg.proc.CSMCalculus = 0; cfg.proc.DiagonalRemove = 0; cfg.proc.HardWall = 0;
    cfg.compute.use_gpu = false;
    fvec = cfg.freqVector;
    mesh = acbeam.mesh.build(cfg);

    % Point source at x = 0.25 m (centre of the offset ROI)
    xs = 0.25;
    [C, ref] = acbeam.synthetic.line(array, [xs 0 0.6], [xs 1e-9 0.6], fvec, numSources=1);
    runFile = fullfile(tmp, 'point.mat');
    acbeam.synthetic.save(runFile, C, cfg);
    acbeam.algorithms.cbf(runFile, array, mesh, cfg);
    mapFile = dir(fullfile(tmp, 'point', 'CBF', '*.mat'));
    mapFile = mapFile(~startsWith({mapFile.name}, 'Spec_'));
    mf = matfile(fullfile(mapFile(1).folder, mapFile(1).name));

    % --- 1. Legacy spectrum = original formula, bit for bit -------------
    cfg.roi.DeltaX = xs;
    sLeg = acbeam.results.spectrum(runFile, cfg, todB=false);
    ix = find(mesh.X(1, :) >= xs - 0.1 & mesh.X(1, :) <= xs + 0.1);
    iy = find(mesh.Y(:, 1) >= -0.1 & mesh.Y(:, 1) <= 0.1);
    b   = mf.b(iy, ix, :);
    PSF = mf.PSF(iy, ix, :);
    sRef = squeeze(sum(abs(b), [1 2])) ./ squeeze(sum(abs(PSF), [1 2]));
    assert(isequal(sLeg, sRef), 'test_psf_legacy:formula', ...
        'Legacy spectrum differs from sum|b|/sum PSF_stored.');
    cfgOld = cfg;
    cfgOld.proc = rmfield(cfgOld.proc, {'PSFlegacy', 'PSFDiagonalRemove'});
    assert(isequal(acbeam.results.spectrum(runFile, cfgOld, todB=false), sLeg), ...
        'test_psf_legacy:missingField', 'Configuration without PSFlegacy is not legacy.');

    % --- 2. Conflicting flags -------------------------------------------
    cfgBad = cfg;
    cfgBad.proc.DiagonalRemove = 1;
    cfgBad.proc.PSFDiagonalRemove = true;
    threw = false;
    try, acbeam.config.validate(cfgBad); catch, threw = true; end
    assert(threw, 'test_psf_legacy:validate', 'validate accepted PSFlegacy with PSFDiagonalRemove.');
    threw = false;
    try
        acbeam.results.spectrum(runFile, cfgBad);
    catch ME
        threw = strcmp(ME.identifier, 'acbeam:results:spectrum:psfLegacyConflict');
    end
    assert(threw, 'test_psf_legacy:conflict', 'spectrum accepted PSFlegacy with PSFDiagonalRemove.');

    % --- 3. ROI-centred PSF ---------------------------------------------
    cfg.proc.PSFlegacy = false;
    cfg.roi.DeltaX = 0;
    cfgL = cfg; cfgL.proc.PSFlegacy = true;
    dC = acbeam.results.spectrum(runFile, cfg) - acbeam.results.spectrum(runFile, cfgL);
    assert(max(abs(dC)) < 1e-9, 'test_psf_legacy:centred', ...
        'ROI-centred and legacy PSF differ for a centred ROI (%.2e dB).', max(abs(dC)));

    cfg.roi.DeltaX = xs;
    eLeg = 10 * log10(sLeg / 4e-10) - ref(:);
    eROI = acbeam.results.spectrum(runFile, cfg) - ref(:);
    eArr = acbeam.results.spectrum(runFile, cfg, array=array) - ref(:);
    fprintf('  legacy PSF (mesh centre): error %+.2f to %+.2f dB\n', min(eLeg), max(eLeg));
    fprintf('  ROI-centred PSF         : error %+.2f to %+.2f dB\n', min(eROI), max(eROI));
    assert(max(abs(eROI)) < max(abs(eLeg)), 'test_psf_legacy:offset', ...
        'ROI-centred PSF does not reduce the offset-ROI error.');
    assert(max(abs(eArr - eROI)) < 1e-10, 'test_psf_legacy:array', ...
        'array option and metadata give different results.');
    files = dir(fullfile(tmp, 'point', 'CBF', 'Spec_*psfROI*.mat'));
    assert(~isempty(files), 'test_psf_legacy:name', 'psfROI tag missing in file name.');
    fprintf('=== test_psf_legacy PASSED ===\n');
end
