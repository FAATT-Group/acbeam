function tests = test_synthetic_and_custom_freq
    tests = functiontests(localfunctions);
end

function test_main(testCase)
% Comprehensive regression and edge-case unit test suite for:
% 1. acbeam.config customFreqVector mechanism & hardened validation
% 2. acbeam.synthetic.line decoupled signature, amplitude validation, and edge cases
% 3. acbeam.synthetic.save safeguards (0-byte recovery, dimension validation)
% 4. End-to-end pipeline: synthetic source -> save -> cbf -> spectrum -> map

close all;

fprintf('=== RUNNING test_synthetic_and_custom_freq ===\n\n');

%% ========================================================================
%% PART 1: acbeam.config customFreqVector tests
%% ========================================================================
fprintf('--- 1. Testing acbeam.config customFreqVector ---\n');

% 1.1 Default state
cfg = acbeam.config();
assert(isempty(cfg.freq.customFreqVector), '[FAIL] Default customFreqVector should be empty.');
assert(cfg.freqResolution > 0, '[FAIL] Default freqResolution should be positive.');

% 1.2 Valid customFreqVector
f_custom = [500, 1000, 2000, 4000];
cfg.freq.customFreqVector = f_custom;
assert(isequal(cfg.freqVector, f_custom), '[FAIL] freqVector did not return customFreqVector as row.');
assert(abs(cfg.freqResolution - mean(diff(f_custom))) < 1e-12, '[FAIL] freqResolution mismatch for custom vector.');
acbeam.config.validate(cfg);
fprintf('  [PASS] Valid customFreqVector verified.\n');

% 1.3 Scalar customFreqVector (Nf = 1)
cfg.freq.customFreqVector = 1500;
assert(isequal(cfg.freqVector, 1500), '[FAIL] freqVector scalar mismatch.');
assert(isnan(cfg.freqResolution), '[FAIL] freqResolution for scalar should be NaN.');
acbeam.config.validate(cfg);
fprintf('  [PASS] Scalar customFreqVector (Nf=1) verified.\n');

% 1.4 Unordered frequencies should fail validation
cfg.freq.customFreqVector = [2000, 1000, 3000];
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject unordered customFreqVector.');
fprintf('  [PASS] Unordered customFreqVector rejected by validation.\n');

% 1.5 Duplicate frequencies should fail validation
cfg.freq.customFreqVector = [1000, 1000, 2000];
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject duplicate frequencies.');
fprintf('  [PASS] Duplicate frequencies rejected by validation.\n');

% 1.6 Inf frequency should fail validation
cfg.freq.customFreqVector = [1000, Inf];
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject Inf frequency.');
fprintf('  [PASS] Inf frequency rejected by validation.\n');

% 1.7 Negative frequency should fail validation
cfg.freq.customFreqVector = [-100, 1000];
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject negative frequency.');
fprintf('  [PASS] Negative frequency rejected by validation.\n');

% 1.8 Invalid SampleRate or BlockOverlap should fail even when customFreqVector is set
cfg.freq.customFreqVector = [1000, 2000];
cfg.freq.SampleRate = -500;
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject invalid SampleRate even with customFreqVector.');

cfg.freq.SampleRate = 51200;
cfg.freq.BlockOverlap = 2.5;
threw = false;
try
    acbeam.config.validate(cfg);
catch
    threw = true;
end
assert(threw, '[FAIL] Validation should reject invalid BlockOverlap even with customFreqVector.');
fprintf('  [PASS] SampleRate and BlockOverlap validation preserved with customFreqVector.\n');

% 1.9 Printing config
cfg.freq.BlockOverlap = 0.75;
cfg.freq.customFreqVector = [1000, 2000, 3000];
acbeam.config.print(cfg);
fprintf('  [PASS] acbeam.config.print formatted customFreqVector successfully.\n\n');


%% ========================================================================
%% PART 2: acbeam.synthetic.line tests
%% ========================================================================
fprintf('--- 2. Testing acbeam.synthetic.line ---\n');

% Setup mock geometry
M = 8;
array = [linspace(-0.2, 0.2, M)', zeros(M, 1), zeros(M, 1)];
start_pt = [0, -0.4, 0.5];
end_pt   = [0,  0.4, 0.5];
fvec     = [1000, 2000, 3000, 4000];
Nf       = numel(fvec);

% 2.1 Default options execution (use_gpu=false default)
[CSM, refSpec, outFvec] = acbeam.synthetic.line(array, start_pt, end_pt, fvec);
assert(isequal(size(CSM), [M, M, Nf]), '[FAIL] CSM size mismatch.');
assert(isequal(size(refSpec), [1, Nf]), '[FAIL] refSpec size mismatch.');
assert(isequal(outFvec, fvec), '[FAIL] outFvec mismatch.');
assert(~isa(CSM, 'gpuArray'), '[FAIL] Default use_gpu should be false.');

% Verify Hermitian symmetry for all slices
for k = 1:Nf
    diff_herm = norm(CSM(:,:,k) - CSM(:,:,k)', 'fro');
    assert(diff_herm < 1e-12, '[FAIL] CSM slice %d is not Hermitian.', k);
end
fprintf('  [PASS] Positional signature and Hermitian symmetry verified.\n');

% 2.2 Vector amplitude matching Nf
amp_vec = [1.0, 2.0, 0.5, 1.5];
[CSM_amp, refSpec_amp, ~] = acbeam.synthetic.line(array, start_pt, end_pt, fvec, amplitude=amp_vec);
assert(isequal(size(refSpec_amp), [1, Nf]), '[FAIL] refSpec_amp size mismatch.');
expected_dB_diff = 10 * log10(amp_vec.^2 / 1.0^2);
actual_dB_diff   = refSpec_amp - refSpec;
assert(max(abs(actual_dB_diff - expected_dB_diff)) < 1e-12, '[FAIL] refSpec amplitude scaling incorrect.');
fprintf('  [PASS] Vector amplitude matching Nf verified.\n');

% 2.3 Amplitude length mismatch should throw descriptive error
threw = false;
try
    acbeam.synthetic.line(array, start_pt, end_pt, fvec, amplitude=[1.0, 2.0]);
catch ME
    threw = true;
    assert(contains(ME.message, 'options.amplitude'), '[FAIL] Error message did not mention options.amplitude.');
end
assert(threw, '[FAIL] synthetic.line should reject mismatched amplitude length.');
fprintf('  [PASS] Amplitude length mismatch rejected.\n');

% 2.4 Negative or non-finite frequencies should throw descriptive error
threw = false;
try
    acbeam.synthetic.line(array, start_pt, end_pt, [-1000, 2000]);
catch
    threw = true;
end
assert(threw, '[FAIL] synthetic.line should reject negative frequencies.');

threw = false;
try
    acbeam.synthetic.line(array, start_pt, end_pt, [1000, Inf]);
catch
    threw = true;
end
assert(threw, '[FAIL] synthetic.line should reject non-finite frequencies.');
fprintf('  [PASS] Negative and Inf frequencies rejected in synthetic.line.\n');

% 2.5 Single frequency execution (Nf = 1)
[CSM_1f, ref_1f, out_1f] = acbeam.synthetic.line(array, start_pt, end_pt, 2500);
assert(size(CSM_1f, 1) == M && size(CSM_1f, 2) == M && size(CSM_1f, 3) == 1, '[FAIL] Single frequency CSM size mismatch.');
assert(isscalar(ref_1f), '[FAIL] Single frequency refSpec must be scalar.');
assert(isequal(out_1f, 2500), '[FAIL] Single frequency fvec mismatch.');
fprintf('  [PASS] Single frequency (Nf=1) synthetic line verified.\n');

% 2.6 Coherent line source
[CSM_coh, ref_coh, ~] = acbeam.synthetic.line(array, start_pt, end_pt, fvec, coherence="coherent");
assert(isequal(size(CSM_coh), [M, M, Nf]), '[FAIL] Coherent CSM size mismatch.');
assert(~isequal(CSM_coh, CSM), '[FAIL] Coherent and incoherent CSMs should differ.');
fprintf('  [PASS] Coherent line source execution verified.\n');

% 2.7 Discretization invariance (J=500 vs J=2000)
[CSM_j1, ref_j1] = acbeam.synthetic.line(array, start_pt, end_pt, fvec, numSources=500);
[CSM_j2, ref_j2] = acbeam.synthetic.line(array, start_pt, end_pt, fvec, numSources=2000);
assert(max(abs(ref_j1 - ref_j2)) < 1e-12, '[FAIL] refSpec must be invariant to numSources.');
expected_unit_dB = 10 * log10( 1.0 / (20e-6)^2 );
assert(max(abs(ref_j1 - expected_unit_dB)) < 1e-10, '[FAIL] refSpec unit amplitude level incorrect.');
pwr_j1 = mean(abs(CSM_j1(1, 1, :)));
pwr_j2 = mean(abs(CSM_j2(1, 1, :)));
rel_diff_pwr = abs(pwr_j1 - pwr_j2) / pwr_j2;
assert(rel_diff_pwr < 0.05, '[FAIL] CSM power did not converge across numSources.');
fprintf('  [PASS] Discretization invariance (refSpec and power convergence across J) verified.\n\n');


%% ========================================================================
%% PART 3: acbeam.synthetic.save safeguards
%% ========================================================================
fprintf('--- 3. Testing acbeam.synthetic.save ---\n');

test_dir = fullfile(tempdir, 'acbeam_test_synthetic_custom');
if exist(test_dir, 'dir')
    rmdir(test_dir, 's');
end
mkdir(test_dir);
cleanup_obj = onCleanup(@() rmdir(test_dir, 's'));

case_name = fullfile(test_dir, 'case_save_test');
cfg = acbeam.config();
cfg.freq.customFreqVector = fvec;

% 3.1 Normal save
save_path = acbeam.synthetic.save(case_name, CSM, cfg);
assert(exist(save_path, 'file') == 2, '[FAIL] Saved CSM file does not exist.');
mf = matfile(save_path);
assert(isequal(size(mf.CSM), [M, M, Nf]), '[FAIL] Saved CSM size mismatch.');
assert(isequal(mf.fvec, fvec), '[FAIL] Saved fvec mismatch.');
fprintf('  [PASS] acbeam.synthetic.save normal save verified.\n');

% 3.2 String scalar target_path compatibility
save_path_str = acbeam.synthetic.save(string(case_name), CSM, cfg);
assert(isequal(save_path, save_path_str), '[FAIL] string target_path did not produce identical path.');
fprintf('  [PASS] string scalar target_path accepted.\n');

% 3.3 Dimension mismatch between CSM and cfg.freqVector should throw error
threw = false;
try
    cfg_bad = acbeam.config();
    cfg_bad.freq.customFreqVector = [1000, 2000]; % only 2 frequencies, CSM has 4
    acbeam.synthetic.save(case_name, CSM, cfg_bad);
catch ME
    threw = true;
    assert(contains(ME.message, 'Dimension mismatch'), '[FAIL] Expected dimension mismatch message.');
end
assert(threw, '[FAIL] synthetic.save should reject CSM slice count mismatching cfg.freqVector.');
fprintf('  [PASS] Dimension mismatch between CSM and cfg.freqVector rejected.\n');

% 3.4 0-byte corrupt file recovery
corrupt_case = fullfile(test_dir, 'case_corrupt_test');
[~, cname, ~] = fileparts(corrupt_case);
cfolder = fullfile(test_dir, cname);
mkdir(cfolder);
cfile = fullfile(cfolder, sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', ...
    round(cfg.freq.SampleRate), cfg.freq.BlockOverlap, cname));
fclose(fopen(cfile, 'w')); % create 0-byte file
assert(dir(cfile).bytes == 0, '[FAIL] Failed to create 0-byte file.');

saved_cpath = acbeam.synthetic.save(corrupt_case, CSM, cfg);
assert(dir(saved_cpath).bytes > 0, '[FAIL] 0-byte file was not successfully recovered.');
fprintf('  [PASS] 0-byte corrupt file recovery verified.\n\n');


%% ========================================================================
%% PART 4: End-to-End Pipeline (Line -> Save -> CBF -> Spectrum -> Map)
%% ========================================================================
fprintf('--- 4. Testing End-to-End Pipeline with customFreqVector ---\n');

e2e_case = fullfile(test_dir, 'e2e_synthetic_custom');
f_pipeline = [1200, 1500, 2000, 2500, 3000];
Nf_p = numel(f_pipeline);

cfg_e2e = acbeam.config();
cfg_e2e.freq.customFreqVector = f_pipeline;
cfg_e2e.mesh.Lx = 0.3;
cfg_e2e.mesh.Ly = 0.5;
cfg_e2e.mesh.gridx = 0.05;
cfg_e2e.mesh.gridy = 0.05;
cfg_e2e.mesh.z     = 0.5;
cfg_e2e.roi.Rx     = 0.2;
cfg_e2e.roi.Ry     = 0.4;
cfg_e2e.proc.CSMCalculus = 0;
cfg_e2e.proc.PSFNorm     = 1;
cfg_e2e.compute.use_gpu  = false;

acbeam.config.validate(cfg_e2e);
mesh_e2e = acbeam.mesh.build(cfg_e2e);

% Step 1: Generate synthetic CSM
[CSM_e2e, refSpec_e2e, ~] = acbeam.synthetic.line(array, start_pt, end_pt, f_pipeline, ...
    numSources=500, coherence="incoherent", amplitude=1.0);

% Step 2: Save CSM
acbeam.synthetic.save(e2e_case, CSM_e2e, cfg_e2e);

% Step 3: Run CBF
acbeam.algorithms.cbf(e2e_case, array, mesh_e2e, cfg_e2e);

% Step 4: Extract integrated ROI spectrum
[spec, freq_out] = acbeam.results.spectrum(e2e_case, cfg_e2e, todB=true);
assert(isequal(freq_out(:), f_pipeline(:)), '[FAIL] Spectrum frequencies do not match customFreqVector.');
assert(numel(spec) == Nf_p, '[FAIL] Spectrum size mismatch.');
assert(all(isfinite(spec)), '[FAIL] Spectrum contains non-finite values.');
fprintf('  [PASS] Spectrum extraction matched all %d custom frequencies.\n', Nf_p);

% Step 5: Load and inspect map slice at k=3 (2000 Hz)
[b_k, m_out] = acbeam.results.map(e2e_case, cfg_e2e, k=3);
assert(isequal(size(b_k), mesh_e2e.gridSize), '[FAIL] Map slice gridSize mismatch.');
assert(all(isfinite(b_k(:))), '[FAIL] Map slice contains non-finite values.');
fprintf('  [PASS] Map slice loaded successfully.\n\n');

fprintf('=== ALL test_synthetic_and_custom_freq TESTS PASSED SUCCESSFULLY! ===\n');
end
