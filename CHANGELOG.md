# Changelog

All notable changes to acbeam are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html):

- **MAJOR** — incompatible changes to the public API or to the output file format;
- **MINOR** — new methods or features, backward compatible;
- **PATCH** — bug fixes, backward compatible.

## [Unreleased]

First public release planned as 1.0.0, together with the SoftwareX submission.

### Changed
- Source code moved to `src/+acbeam` and license file renamed to `LICENSE.txt`
  (SoftwareX repository layout). `install.m` registers `src/` and removes the
  repository root left on the path by earlier installations: run `install`
  again after updating.

### Added
- Cross-spectral matrix estimation (`acbeam.csm.build`) with Welch averaging
  vectorized through cuFFT and batched GEMM (`pagemtimes`), strict Hermitian
  enforcement, generic time-series input (any DAQ or in-memory matrix) and
  memory-bounded block batching with GPU-to-CPU fallback on out-of-memory.
- Partial CSM loading by frequency slice (`acbeam.csm.load`), diagonal removal,
  coherence weighting and `acbeam.csm.preprocess` (weighting, diagonal removal
  and hard-wall correction in a single call).
- Convective monopole steering vectors (`acbeam.steering.monopole`) and compact
  dipole steering vectors with prescribed axis (`acbeam.steering.dipole`,
  Liu et al. 2008, Eq. 26), both evaluated in frequency batches.
- Conventional Beamforming (`acbeam.algorithms.cbf`), the reference
  implementation for new methods.
- Dipole Beamforming with fixed orientation (`acbeam.algorithms.dbf`).
  Experimental: not yet validated against reference data.
- `acbeam.io.Checkpoint`: v7.3 output files with partial writes, resume from
  the last saved frequency (`startFrom="latestFreq"`), recovery of empty or
  corrupt files, parameter signature (`meta`) checked on resume, several
  outputs per file and an atomic `"final"` mode.
- Point spread function and beamwidth (`acbeam.array.psf`,
  `acbeam.array.beamwidth`).
- ROI-integrated spectra for several planes and ROIs (`acbeam.results.spectrum`)
  and map inspection (`acbeam.results.map`).
- Synthetic distributed line sources with partial coherence
  (`acbeam.synthetic.line`, `acbeam.synthetic.save`) and custom frequency vectors.
- Utilities: microphone calibration, SCADAS and UFF readers, compact output
  file naming within the Windows MAX_PATH limit, GPU device resolution with CPU
  fallback, and `install.m` with persistent path setup on Linux and macOS.
- Test suites in `tests/` and contributor guide (`CONTRIBUTING.md`).
