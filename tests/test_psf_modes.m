function test_psf_modes()
% TEST_PSF_MODES  PSF normalization of acbeam.results.spectrum.
%
% 1. The defaults are PSFCenter = "mesh" and PSFSteering = "phase", and the
%    default spectrum is exactly sum|b| / sum PSF_stored over the ROI
%    (original methodology), also when the fields are absent from cfg.proc.
% 2. The removed options PSFDiagonalRemove = true and PSFlegacy = false, and
%    invalid values, are rejected.
% 3. "roi" + "phase": equals the default for a ROI centred on the mesh, and
%    reduces the error for a point source at the centre of an offset ROI.
% 4. "monopole": a point source at the PSF centre is recovered exactly
%    without diagonal removal, "mesh" and "roi" coincide for a centred ROI,
%    and with diagonal removal the error stays small.
% 5. The array option equals the metadata, and the file tags are written.

    fprintf('=== RUNNING test_psf_modes ===\n');
    tmp = fullfile(tempdir, ['acbeam_psfmodes_' char(matlab.lang.internal.uuid())]);
    mkdir(tmp);
    cleanupObj = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>

    k = (0:23)';
    array = [0.3 * sqrt((k + 0.5) / 24) .* [cos(k * 2.4) sin(k * 2.4)], zeros(24, 1)];

    cfg = acbeam.config();
    assert(cfg.proc.PSFCenter == "mesh" && cfg.proc.PSFSteering == "phase", ...
        'test_psf_modes:default', 'The default PSF must be "mesh" + "phase".');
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
    spec = @(c, varargin) acbeam.results.spectrum(runFile, c, varargin{:});
    withPSF = @(c, centre, steering) setPSF(c, centre, steering);

    % --- 1. Default spectrum = original formula, bit for bit -----------
    cfg.roi.DeltaX = xs;
    sLeg = spec(cfg, todB=false);
    ix = find(mesh.X(1, :) >= xs - 0.1 & mesh.X(1, :) <= xs + 0.1);
    iy = find(mesh.Y(:, 1) >= -0.1 & mesh.Y(:, 1) <= 0.1);
    b   = mf.b(iy, ix, :);
    PSF = mf.PSF(iy, ix, :);
    sRef = squeeze(sum(abs(b), [1 2])) ./ squeeze(sum(abs(PSF), [1 2]));
    assert(isequal(sLeg, sRef), 'test_psf_modes:formula', ...
        'Default spectrum differs from sum|b|/sum PSF_stored.');
    cfgOld = cfg;
    cfgOld.proc = rmfield(cfgOld.proc, {'PSFCenter', 'PSFSteering'});
    assert(isequal(spec(cfgOld, todB=false), sLeg), 'test_psf_modes:missingField', ...
        'Configuration without PSFCenter/PSFSteering is not the original normalization.');
    cfgOld.proc.PSFlegacy = true;                     % harmless leftover of older scripts
    cfgOld.proc.PSFDiagonalRemove = false;
    assert(isequal(spec(cfgOld, todB=false), sLeg), 'test_psf_modes:leftover', ...
        'PSFlegacy = true / PSFDiagonalRemove = false changed the result.');

    % --- 2. Removed options and invalid values --------------------------
    bad = {struct('f', 'PSFDiagonalRemove', 'v', true), struct('f', 'PSFlegacy', 'v', false)};
    for ib = 1:numel(bad)
        cfgBad = cfg;
        cfgBad.proc.(bad{ib}.f) = bad{ib}.v;
        assert(throws(@() acbeam.config.validate(cfgBad)), 'test_psf_modes:validate', ...
            'validate accepted the removed option %s.', bad{ib}.f);
        assert(throws(@() spec(cfgBad), 'acbeam:results:spectrum:psfRemoved'), ...
            'test_psf_modes:removed', 'spectrum accepted the removed option %s.', bad{ib}.f);
    end
    assert(throws(@() acbeam.config.validate(withPSF(cfg, "centre", "phase"))), ...
        'test_psf_modes:center', 'validate accepted PSFCenter = "centre".');
    assert(throws(@() acbeam.config.validate(withPSF(cfg, "roi", "dipole"))), ...
        'test_psf_modes:steering', 'validate accepted PSFSteering = "dipole".');

    % --- 3. "roi" + "phase" ---------------------------------------------
    cfgC = cfg; cfgC.roi.DeltaX = 0;
    dC = spec(withPSF(cfgC, "roi", "phase")) - spec(cfgC);
    assert(max(abs(dC)) < 1e-9, 'test_psf_modes:centred', ...
        '"roi" and "mesh" phase PSFs differ for a centred ROI (%.2e dB).', max(abs(dC)));
    eLeg = 10 * log10(sLeg / 4e-10) - ref(:);
    eROI = spec(withPSF(cfg, "roi", "phase")) - ref(:);
    assert(max(abs(eROI)) < max(abs(eLeg)), 'test_psf_modes:offset', ...
        'The ROI-centred PSF does not reduce the offset-ROI error.');

    % --- 4. "monopole" ----------------------------------------------------
    eMon = spec(withPSF(cfg, "roi", "monopole")) - ref(:);
    assert(max(abs(eMon)) < 1e-6, 'test_psf_modes:monopole', ...
        'Point source not recovered with the monopole PSF (%.2e dB).', max(abs(eMon)));
    dM = spec(withPSF(cfgC, "roi", "monopole")) - spec(withPSF(cfgC, "mesh", "monopole"));
    assert(max(abs(dM)) < 1e-9, 'test_psf_modes:monopoleCentred', ...
        '"roi" and "mesh" monopole PSFs differ for a centred ROI (%.2e dB).', max(abs(dM)));
    eMesh = spec(withPSF(cfg, "mesh", "monopole")) - ref(:);

    cfgDR = withPSF(cfg, "roi", "monopole"); cfgDR.proc.DiagonalRemove = 1;
    acbeam.algorithms.cbf(runFile, array, mesh, cfgDR);
    eDR = spec(cfgDR) - ref(:);
    assert(max(abs(eDR)) < 1, 'test_psf_modes:monopoleDR', ...
        'Monopole PSF error with diagonal removal above 1 dB (%.2f dB).', max(abs(eDR)));

    fprintf('  mesh + phase (original) : error %+.2f to %+.2f dB\n', min(eLeg), max(eLeg));
    fprintf('  roi  + phase            : error %+.2f to %+.2f dB\n', min(eROI), max(eROI));
    fprintf('  mesh + monopole         : error %+.2f to %+.2f dB\n', min(eMesh), max(eMesh));
    fprintf('  roi  + monopole         : error %+.2f to %+.2f dB\n', min(eMon), max(eMon));
    fprintf('  roi  + monopole, DR map : error %+.2f to %+.2f dB\n', min(eDR), max(eDR));

    % --- 5. array option and file tags ------------------------------------
    acbeam.algorithms.cbf(runFile, array, mesh, cfg);                 % map without DR again
    eArr = spec(withPSF(cfg, "roi", "monopole"), array=array) - ref(:);
    assert(max(abs(eArr - eMon)) < 1e-10, 'test_psf_modes:array', ...
        'array option and metadata give different results.');
    for tag = ["psfROI", "psfMonopole", "psfROIMonopole"]
        files = dir(fullfile(tmp, 'point', 'CBF', "Spec_*" + tag + "*.mat"));
        names = string({files.name});
        assert(any(contains(names, tag + ".mat") | contains(names, tag + "_")), ...
            'test_psf_modes:name', '%s tag missing in file name.', tag);
    end
    fprintf('=== test_psf_modes PASSED ===\n');
end

function cfg = setPSF(cfg, centre, steering)
    cfg.proc.PSFCenter   = centre;
    cfg.proc.PSFSteering = steering;
end

function tf = throws(fn, id)
    tf = false;
    try
        fn();
    catch ME
        tf = nargin < 2 || strcmp(ME.identifier, id);
    end
end
