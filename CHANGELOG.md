# Changelog

All notable changes to acbeam are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html):

- **MAJOR** — incompatible changes to the public API or to the output file format;
- **MINOR** — new methods or features, backward compatible;
- **PATCH** — bug fixes, backward compatible.

## [Unreleased]

## [0.1.0] - 2026-12-30

First public release. Research software under active development: the
conventional beamforming pipeline is validated, dipole beamforming is
experimental, and interfaces may change within the 0.x series. Released under
a non-commercial academic license adapted from the SPOD MATLAB license (see
`LICENSE`), with archival and DOI through Zenodo (`.zenodo.json`).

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
  Liu et al. 2008, Eq. 26), both evaluated in frequency batches. The dipole
  vector uses a dimensionless directivity and the normalization of the full
  vector (Sijtsma form, with and without diagonal removal), so DBF returns
  the dipole level in its direction of maximum radiation, independent of
  orientation.
- Conventional Beamforming (`acbeam.algorithms.cbf`), the reference
  implementation for new methods.
- Dipole Beamforming with fixed orientation (`acbeam.algorithms.dbf`),
  validated against the simulations of Liu et al. (2008), Tables II and V
  (`examples/validation/dbf_liu2008/`).
- `acbeam.io.Checkpoint`: v7.3 output files with partial writes, resume from
  the last saved frequency (`startFrom="latestFreq"`), recovery of empty or
  corrupt files, parameter signature (`meta`) checked on resume, several
  outputs per file and an atomic `"final"` mode.
- Point spread function and beamwidth (`acbeam.array.psf`,
  `acbeam.array.beamwidth`).
- ROI-integrated spectra for several planes and ROIs (`acbeam.results.spectrum`)
  and map inspection (`acbeam.results.map`).
- PSF normalization of ROI spectra (`|b|` integrated over the ROI) set by two
  independent options:
  - `cfg.proc.PSFCenter`: position of the unit source of the PSF, `"mesh"`
    (default) or `"roi"`.
  - `cfg.proc.PSFSteering`: `"phase"` (default, phase-only vectors without
    flow, `1/M`, unit peak) or `"monopole"` (the steering vectors of the map,
    `acbeam.steering.monopole` with Mach number, amplitude `R_on/R_mn` and
    normalization, so that a point source at the PSF centre is recovered).
  - `"mesh"` + `"phase"` is the original methodology, unchanged: the PSF stored
    in the CBF file. For a ROI not centred on the mesh this PSF is integrated
    off its peak and overestimates the level. The other combinations are
    computed over the ROI points (file tags `psfROI`, `psfMonopole`,
    `psfROIMonopole`).
  - The options `PSFlegacy` and `PSFDiagonalRemove` (PSF with diagonal removal
    and signed ROI sum, non-positive at many frequencies on wind-tunnel data)
    were removed before the release. `PSFlegacy = false` or
    `PSFDiagonalRemove = true` raise an error.
- `cfg.compute.compressOutput` (default `true`): with `false`, CBF/DBF map files
  are created by `save -v7.3 -nocompression`, so checkpoint writes and partial
  reads skip HDF5 deflate. For a 241 x 241 x 601 map, allocation plus writes
  drop from 8.1 s to 1.1 s, for a file about 1.5 times larger.
- Synthetic distributed line sources with partial coherence
  (`acbeam.synthetic.line`, `acbeam.synthetic.save`) and custom frequency vectors.
- Utilities: microphone calibration, SCADAS and UFF readers, compact output
  file naming within the Windows MAX_PATH limit, GPU device resolution with CPU
  fallback, and `install.m` with persistent path setup on Linux and macOS.
- Test suites in `tests/` (including `test_dipole_steering`) and contributor
  guide (`CONTRIBUTING.md`).

### Fixed
- Dipole steering vector (pre-release code): the dimensional term DPL was
  applied after the monopole normalization, which scaled DBF levels by about
  (omega/c)^2 and made them depend on the dipole orientation, and the time-delay
  gradient used the opposite flow direction to `acbeam.steering.monopole`.
  See `examples/validation/dbf_liu2008/REPORT.md`.
