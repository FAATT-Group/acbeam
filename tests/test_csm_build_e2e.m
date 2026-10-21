%% test_csm_build_e2e.m
% End-to-end verification of acbeam.csm.build and acbeam.csm.load
clc;
clear;

fprintf('=== Testing acbeam.csm.build End-to-End ===\n');

testDir = fullfile(tempdir, 'acbeam_test_csm_build');
if exist(testDir, 'dir'), rmdir(testDir, 's'); end
mkdir(testDir);

cleanup = onCleanup(@() rmdir(testDir, 's'));

% Configure
cfg = acbeam.config();
cfg.freq.SampleRate = 51200;
cfg.freq.nfft = 4096;
cfg.freq.BlockOverlap = 0.75;
cfg.freq.fRange = [1000 5000];
cfg.compute.use_gpu = true;

% Synthetic test data: 8 microphones, 20000 samples
M = 8;
N = 20000;
rng(123);
data = randn(N, M);

target_file = fullfile(testDir, 'synthetic_run.mat');

% 1. Test build on GPU
fprintf('\n1. Testing build with use_gpu = true...\n');
acbeam.csm.build(target_file, data, cfg);

% 2. Test load full CSM
CSM_full = acbeam.csm.load(target_file, cfg);
Nf_expected = numel(cfg.freqVector);
assert(isequal(size(CSM_full), [M, M, Nf_expected]), ...
    'CSM dimensions [%s] do not match expected [%d, %d, %d]', ...
    mat2str(size(CSM_full)), M, M, Nf_expected);
fprintf('[PASS] Full CSM dimensions verified: [%d x %d x %d]\n', size(CSM_full, 1), size(CSM_full, 2), size(CSM_full, 3));

% 3. Test Hermitian property
for k = 1:Nf_expected
    Sk = CSM_full(:, :, k);
    diff_herm = norm(Sk - Sk', 'fro');
    assert(diff_herm < 1e-12, 'Frequency slice %d is not Hermitian! diff = %e', k, diff_herm);
    assert(isreal(diag(Sk)), 'Frequency slice %d diagonal has imaginary part!', k);
end
fprintf('[PASS] Strict Hermiticity and real diagonal verified for all %d frequency slices.\n', Nf_expected);

% 4. Test partial slice loading via acbeam.csm.load(..., k=10)
k_test = 10;
CSM_k = acbeam.csm.load(target_file, cfg, k=k_test);
assert(isequal(size(CSM_k), [M, M]), 'Single slice is not [M x M]');
assert(norm(CSM_k - CSM_full(:, :, k_test), 'fro') < 1e-12, ...
    'Partial slice does not match full CSM slice!');
fprintf('[PASS] Partial slice loading (k=%d) verified.\n', k_test);

% 5. Test build on CPU fallback
fprintf('\n2. Testing build with use_gpu = false (CPU path)...\n');
cfg.compute.use_gpu = false;
% Remove old file
csm_file = fullfile(testDir, 'synthetic_run', sprintf('CSM_%dHz_Overlap_%.2f_synthetic_run.mat', cfg.freq.SampleRate, cfg.freq.BlockOverlap));
delete(csm_file);

acbeam.csm.build(target_file, data, cfg);
CSM_cpu = acbeam.csm.load(target_file, cfg);

diff_gpu_cpu = max(abs(CSM_full(:) - CSM_cpu(:)));
fprintf('Max absolute diff between GPU and CPU: %e\n', diff_gpu_cpu);
assert(diff_gpu_cpu < 1e-12, 'GPU and CPU outputs diverge!');
fprintf('[PASS] CPU and GPU outputs match within %e.\n', diff_gpu_cpu);

% 6. Test direct CSM .mat path loading
fprintf('\n3. Testing direct path loading to CSM .mat file...\n');
CSM_direct = acbeam.csm.load(csm_file, cfg);
assert(isequal(size(CSM_direct), size(CSM_cpu)), 'Direct CSM load size mismatch');
assert(norm(CSM_direct(:) - CSM_cpu(:), 'fro') < 1e-12, 'Direct CSM load content mismatch');
fprintf('[PASS] Direct CSM .mat path loading verified.\n');

% 7. Test resolution when raw data .mat file exists on disk (must not be confused with CSM)
fprintf('\n4. Testing resolution when raw data .mat file exists on disk...\n');
save(target_file, 'data');  % creates synthetic_run.mat containing only 'data'
CSM_from_raw = acbeam.csm.load(target_file, cfg);
assert(norm(CSM_from_raw(:) - CSM_cpu(:), 'fro') < 1e-12, ...
    'Failed to resolve canonical subfolder CSM when raw .mat exists');
fprintf('[PASS] Resolution of subfolder CSM with existing raw .mat file verified.\n');

% 8. Test matfile reference loading (k = -1)
fprintf('\n5. Testing matfile reference loading (k = -1)...\n');
mf_ref = acbeam.csm.load(target_file, cfg, k=-1);
assert(isa(mf_ref, 'matlab.io.MatFile'), 'k=-1 did not return a MatFile object');
assert(isequal(size(mf_ref, 'CSM'), [M, M, Nf_expected]), 'MatFile CSM size mismatch');
fprintf('[PASS] MatFile reference loading verified.\n');

fprintf('\n=== ALL END-TO-END CSM TESTS PASSED! ===\n');
