# acbeam — Acoustic Beamforming Library for MATLAB

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25810925.svg)](https://doi.org/10.5281/zenodo.25810925)
[![GitHub release](https://img.shields.io/github/v/release/FAATT-Group/acbeam)](https://github.com/FAATT-Group/acbeam/releases/latest)

A reusable MATLAB library for frequency-domain acoustic beamforming with microphone arrays: conventional beamforming (CBF), dipole beamforming with prescribed orientation (DBF), and the building blocks to add new methods. Designed to be installed once and used across multiple projects without copying code.

> **Note:** acbeam is research software under active development (v0.x). Only the conventional beamforming pipeline has been validated, and interfaces may change between releases. See [Development Status](#development-status). Free for academic and non-commercial use, see [License](#license).

---

## Table of Contents

- [Overview](#overview)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Pipeline](#pipeline)
- [Steering Vector Normalization](#steering-vector-normalization)
- [Output Files and Resuming](#output-files-and-resuming)
- [Library Structure](#library-structure)
- [Configuration Reference](#configuration-reference)
- [GPU Acceleration](#gpu-acceleration)
- [Running the Tests](#running-the-tests)
- [Contributing and Versioning](#contributing-and-versioning)
- [Development Status](#development-status)
- [Citing acbeam](#citing-acbeam)
- [Authors](#authors)
- [Acknowledgments](#acknowledgments)
- [References](#references)
- [License](#license)

---

## Overview

`acbeam` computes acoustic source maps from microphone array measurements in the frequency domain. The reference method is **Conventional Beamforming (CBF)**, which estimates the acoustic power spectral density at each point of a scan plane by steering the array toward that point and filtering the measured Cross-Spectral Matrix (CSM). **Dipole Beamforming (DBF)** with a prescribed dipole axis (Liu et al., 2008) is also available, validated against the simulations of Liu et al. (see [`examples/validation/dbf_liu2008/REPORT.md`](examples/validation/dbf_liu2008/REPORT.md)).

The library is organized as a MATLAB package (`+acbeam`) with sub-packages for each processing stage. It is designed to be a reusable dependency, installed once and used from any project folder without copying files.

**Key features:**
- CSM estimation with Welch averaging, vectorized through multidimensional FFT and batched tensor products (`pagemtimes`) with strict Hermitian enforcement, on GPU or CPU
- Raw time-series input from any data acquisition system (NI, B&K, SCADAS, custom DAQ, synthetic) or an in-memory matrix (`data=raw_data`), plus a SCADAS/Siemens reader (`acbeam.utils.read_scadas`)
- Vectorized monopole and dipole steering vectors with convective (Mach number) correction
- PSF normalization, diagonal removal, coherence-based array shading and hard-wall correction
- GPU acceleration via `gpuArray` with automatic CPU fallback
- Out-of-core processing: the CSM is read and the maps are written in frequency slices via `matfile`
- Resumable runs: interrupted runs restart from the last saved frequency, completed runs are skipped, and runs with changed parameters are recomputed
- ROI-integrated spectra for several planes and regions, and synthetic distributed line sources for benchmarking

---

## Requirements

- **MATLAB R2021a or newer** (name-value call syntax such as `data=raw_data`, `pagemtimes`)
- **Signal Processing Toolbox** (spectral windows used in the CSM estimation)
- **Parallel Computing Toolbox** and a CUDA-capable GPU, *optional*, only for GPU acceleration

---

## Installation

Clone or download the repository to a fixed location on your machine:

```bash
# Windows
git clone https://github.com/FAATT-Group/acbeam.git C:/libs/acbeam

# Linux / macOS
git clone https://github.com/FAATT-Group/acbeam.git ~/libs/acbeam
```

### Using a released version

The `main` branch is the development line. Released versions are git tags (`v0.1.0`, `v0.2.0`, ...) following [Semantic Versioning](https://semver.org) and are listed under [Releases](https://github.com/FAATT-Group/acbeam/releases) and in [CHANGELOG.md](CHANGELOG.md). For reproducible results, use a release:

```bash
git clone https://github.com/FAATT-Group/acbeam.git ~/libs/acbeam
cd ~/libs/acbeam
git checkout v0.1.0   # replace by the desired release
```

### Registering the path

Run `install.m` **once** in MATLAB to register the library path:

```matlab
cd C:/libs/acbeam   % or cd ~/libs/acbeam on Linux/macOS
install
```

After that, MATLAB remembers the path across sessions. No need to run `install` again unless you reinstall MATLAB.

### Linux and macOS Note (Persistent Path Permissions)

On Linux and macOS, the system `pathdef.m` inside `/usr/local/MATLAB/...` is usually read-only. `install.m` handles this automatically by saving the path to your user folder (`userpath` or `~/matlab/pathdef.m`). Only if `install` reports that the path could not be saved, persist it manually:

1. Create a user-level MATLAB folder if it does not already exist:
   ```bash
   mkdir -p ~/matlab
   ```
2. In MATLAB, save the search path directly to your user folder:
   ```matlab
   savepath('~/matlab/pathdef.m')
   ```
   *MATLAB automatically loads `~/matlab/pathdef.m` on startup across all future sessions.*

3. **Alternative (via `startup.m`):** You can also add the repository path to `~/matlab/startup.m`:
   ```matlab
   addpath('~/libs/acbeam');
   ```

**To update the library** (development line, or before checking out a newer release):

```bash
# Windows
cd C:/libs/acbeam

# Linux / macOS
cd ~/libs/acbeam

git pull
```

Then in MATLAB (only needed after changes to class definitions):

```matlab
clear functions
rehash
```

> **Important:** Do not work inside the `acbeam` folder. Keep your scripts, data, and results in a separate project directory.

---

## Quick Start

```matlab
%% 1. Create configuration object
cfg = acbeam.config();
cfg.physics.c          = 343.0;
cfg.physics.Mach       = 0.088;
cfg.freq.SampleRate    = 51200;
cfg.freq.nfft          = 16384;
cfg.freq.fRange        = [500 10000];
cfg.freq.BlockOverlap  = 0.75;
cfg.mesh.Lx            = 1.0;
cfg.mesh.Ly            = 1.0;
cfg.mesh.z             = 1.22;
cfg.mesh.gridx         = 0.04;
cfg.mesh.gridy         = 0.04;
cfg.roi.Rx             = 0.4;
cfg.roi.Ry             = 0.6;
cfg.proc.DiagonalRemove = 1;
cfg.proc.PSFNorm        = 1;

% validate before running
acbeam.config.validate(cfg);
acbeam.config.print(cfg);

%% 2. Load microphone array coordinates [M x 3] in meters
array = load('array_35mics.txt');

%% 3. Build scan plane grid
mesh = acbeam.mesh.build(cfg);

%% 4. Compute CSM (or load if already computed)
cfg.proc.CSMCalculus = 1;   % 0 = load existing, 1 = compute

%% 5. Run beamforming
run_file = 'data/run01.mat';
acbeam.algorithms.cbf(run_file, array, mesh, cfg);

% Alternative 1: pass in-memory raw time-series matrix directly:
% raw_data = randn(50000, 35);
% acbeam.algorithms.cbf(run_file, array, mesh, cfg, data=raw_data);
%
% Alternative 2: resume interrupted beamforming run from last saved frequency:
% acbeam.algorithms.cbf(run_file, array, mesh, cfg, startFrom="latestFreq");

%% 6. Load and plot a frequency map
fvec = cfg.freqVector;
k    = find(fvec >= 2000, 1);
[b_k, mesh] = acbeam.results.map(run_file, cfg, k=k, plot=true, ...
                  freq_Hz=fvec(k), plotROI=true);

%% 7. Compute and plot spectrum
[spec, freq] = acbeam.results.spectrum(run_file, cfg);
figure;
semilogx(freq, spec, 'LineWidth', 1.5);
xlabel('Frequency [Hz]', 'Interpreter', 'latex');
ylabel('PSD [dB/Hz]',    'Interpreter', 'latex');
grid on;
```

---

## Pipeline

```mermaid
flowchart TD
    A([Raw microphone data<br/>run_file or data matrix]) --> B
    C([cfg<br/>acbeam.config]) --> B
    D([Microphone positions<br/>array M×3]) --> G

    subgraph PRE [Once per run]
        B[acbeam.csm.build<br/>CSM M×M×Nf, saved v7.3]
        E[acbeam.mesh.build<br/>scan plane grid] --> G
        G[acbeam.array.psf<br/>PSF Ny×Nx×Nf]
        H[acbeam.io.Checkpoint<br/>resume, skip or recompute]
    end

    subgraph LOOP [Loop over frequency batches]
        I[acbeam.csm.load<br/>CSM slice M×M×nf] --> J
        S[acbeam.steering.monopole / dipole<br/>h for the batch, M×Ngrid×nf] --> J
        J[acbeam.csm.preprocess<br/>coherence weighting →<br/>diagonal removal →<br/>hard-wall correction] --> K
        K[Kernel<br/>b = hᴴ · CSM · h] --> L
        L[Checkpoint.write<br/>partial write, latestFreqIdx]
    end

    subgraph POST [Post-processing]
        Q[acbeam.results.map<br/>map in dB, plot]
        R[acbeam.results.spectrum<br/>ROI integration with PSF normalization]
    end

    PRE --> LOOP
    LOOP --> POST

    style PRE  fill:none,stroke:#555,stroke-dasharray:5
    style LOOP fill:none,stroke:#555,stroke-dasharray:5
    style POST fill:none,stroke:#555,stroke-dasharray:5
```

---

## Steering Vector Normalization

`acbeam` implements the steering vector formulations and scaling normalization described by **Amaral et al. (2019)**. The goal of this normalization is to ensure that the acoustic source power map $b_n(f)$ is independent of the number of microphones $M$ and the physical aperture of the array.

For a source at grid point $n$ and microphone $m$, let $g_{m,n}(f)$ be the convective monopole transfer function (Green's function with Mach convective corrections):

$$ g_{m,n}(f) = \frac{R_{on}}{R_{mn}} e^{-j 2\pi f (t_e - t_0)} $$

where $A_{m,n} = |g_{m,n}(f)| = R_{on}/R_{mn}$ is the frequency-independent wave propagation amplitude.

The steering vector $\mathbf{h}_n(f)$ is computed inside `+acbeam/+steering/monopole.m` using one of two normalization denominators, depending on the status of CSM Diagonal Removal (`cfg.proc.DiagonalRemove`):

### 1. Without Diagonal Removal (`DiagonalRemove = 0`)
Following Equation (2) in Amaral et al. (2019), the denominator is the square root of the full double summation over all microphone pairs:

$$ \text{norm}(n) = \sqrt{\sum_{m=1}^M \sum_{m'=1}^M A_{m,n} A_{m',n}} = \sum_{m=1}^M A_{m,n} $$

In MATLAB:
```matlab
norm = sum(A, 1);
```

### 2. With Diagonal Removal (`DiagonalRemove = 1`)
When the diagonal of the Cross-Spectral Matrix is removed to mitigate microphone self-noise, the auto-power terms on the diagonal of the CSM are zeroed. To prevent this from changing the estimated level of a point source, the denominator of the beamforming equation must exclude the self-product terms. Following Equation (3) in the paper, the normalization factor becomes:

$$ \text{norm}(n) = \sqrt{\sum_{m \neq m'} A_{m,n} A_{m',n}}$$

To compute this double summation over all off-diagonal products efficiently (reducing the complexity from $\mathcal{O}(M^2)$ to $\mathcal{O}(M)$), `acbeam` uses the following algebraic identity:

$$ \sum_{m \neq m'} A_m A_{m'} = \left(\sum_{m=1}^M A_m\right)^2 - \sum_{m=1}^M A_m^2 $$

In MATLAB:
```matlab
norm = sqrt(sum(A, 1).^2 - sum(A.^2, 1));
```

This normalization is applied natively to the steering vector when generating it. This simplifies the conventional beamforming calculation inside the loop of `+acbeam/+algorithms/cbf.m` to the standard formulation:

$$ b_n(f) = \mathbf{h}_n(f)^H \mathbf{CSM}(f) \mathbf{h}_n(f) $$

---

## Output Files and Resuming

Each method writes one v7.3 MAT-file per run, by default in `<run_dir>/<run_name>/<METHOD>/` (e.g. `.../run01/CBF/CBF_51k_ov75_L1.000_1.000_d0.040_0.040_C0.00_0.00_z1.220.mat`). The file contains:

| Variable | Content |
|---|---|
| `b` | source map `[Ny × Nx × Nf]`, complex single |
| `fvec` | frequency vector `[1 × Nf]` [Hz] |
| `mesh`, `z` | scan grid and array-to-plane distance [m] |
| `PSF` | point spread function `[Ny × Nx × Nf]` |
| `latestFreqIdx` | number of frequencies already written |
| `meta` | method name and the parameters that define the result |
| `dipole_axis` | DBF only: prescribed dipole orientation |

The maps are written in batches of `saveBatch` frequencies (default 64). Calling a method again with `startFrom="latestFreq"`:

- resumes an interrupted run from `latestFreqIdx + 1`;
- skips a completed run without loading the CSM;
- recomputes from scratch, with a warning, if the stored parameters (`meta`) differ from the current ones;
- removes and recomputes empty or corrupt files.

Files written by versions without `meta` are still read and resumed. The file name does not encode every parameter: for instance, DBF runs with different `dipole_axis` in the same folder overwrite each other.

---

## Library Structure

```
acbeam/
│
├── install.m                       run once after cloning
│
└── +acbeam/
    │
    ├── config.m                    classdef — configuration object
    │     acbeam.config()           create with defaults
    │     acbeam.config.validate()  check consistency
    │     acbeam.config.print()     display summary
    │     cfg.freqVector            dependent: frequency vector [Hz]
    │     cfg.freqResolution        dependent: bin width [Hz]
    │     cfg.numberOfBlocks(N)     method: number of Welch blocks
    │
    ├── +csm/                       cross-spectral matrix
    │   ├── build.m                 compute CSM from raw data, save v7.3
    │   ├── load.m                  load full CSM or single frequency slice
    │   ├── diagRemove.m            zero main diagonal
    │   ├── coherenceWeighting.m    per-mic coherence weights [M×1]
    │   └── preprocess.m            CW + diagonal removal + hard-wall correction
    │
    ├── +mesh/                      scan plane grid
    │   ├── build.m                 dispatch to mesh type
    │   └── rectangular.m           uniform Cartesian grid
    │
    ├── +steering/                  array steering (propagation models)
    │   ├── monopole.m              free-field monopole + Mach correction
    │   └── dipole.m                compact dipole of prescribed axis + Mach correction
    │
    ├── +array/                     array characterization
    │   ├── psf.m                   Point Spread Function [Ny×Nx×Nf]
    │   └── beamwidth.m             −3dB beamwidth per frequency [Hz]
    │
    ├── +synthetic/                 synthetic acoustic source benchmark
    │   ├── line.m                  synthetic distributed line source CSM
    │   └── save.m                  saves synthetic CSM to acbeam format
    │
    ├── +algorithms/                beamforming algorithms
    │   ├── cbf.m                   Conventional Beamforming (reference implementation)
    │   └── dbf.m                   Dipole Beamforming, fixed orientation
    │                               (DAMAS, CLEAN-SC — future; see CONTRIBUTING.md)
    │
    ├── +io/                        output files
    │   └── Checkpoint.m            partial writes, resume, corrupt-file recovery, meta check
    │
    ├── +results/                   post-processing and visualization
    │   ├── map.m                   load map, convert to dB, plot
    │   └── spectrum.m              integrate over ROI → spectrum
    │
    └── +utils/                     shared utilities and preprocessing
        ├── read_scadas.m           read SCADAS/Siemens .mat time series data
        ├── calibrate.m             compute microphone calibration factors
        ├── readuff.m               read Universal File Format (.unv/uff)
        ├── to_device.m             transfer array to GPU or CPU
        ├── resolveDevice.m         check GPU once, fall back to CPU
        ├── filename.m              generates standard result filenames
        ├── outputPath.m            output folder + file name of a method
        ├── mustBeMatrixOrMatFile.m validation helper for matrices
        └── mustBeTextOrFunction.m  validation helper
```

---

## Configuration Reference

All parameters are set on a `acbeam.config` object. Fields with their defaults:

```matlab
cfg = acbeam.config();

% Physics
cfg.physics.c          = 343.0;    % speed of sound [m/s]
cfg.physics.Mach       = 0;        % freestream Mach number
cfg.physics.U          = 0;        % freestream velocity [m/s]
cfg.physics.ArrayUnit  = 1;        % 1=meters, 2=inches

% Frequency
cfg.freq.SampleRate       = 51200;      % sample rate [Hz]
cfg.freq.nfft             = 16384;      % FFT block size (power of 2 recommended)
cfg.freq.BlockOverlap     = 0.75;       % Welch overlap [0–1]
cfg.freq.DataFraction     = 1.0;        % fraction of signal to use
cfg.freq.fRange           = [0 Inf];    % frequency range to process [Hz]
cfg.freq.window           = 'hanning';  % spectral window ('hanning', 'hamming', 'rectwin')
cfg.freq.customFreqVector = [];         % custom arbitrary frequency vector [Hz]

% Mesh
cfg.mesh.Lx                 = 1.0;          % scan plane width [m]
cfg.mesh.Ly                 = 1.0;          % scan plane height [m]
cfg.mesh.z                  = 1.0;          % array-to-plane distance [m]
cfg.mesh.Cx                 = 0;            % center x [m]
cfg.mesh.Cy                 = 0;            % center y [m]
cfg.mesh.MeshExtension      = 0.0;          % mesh extension factor
cfg.mesh.gridx              = 0.04;         % grid spacing x [m]
cfg.mesh.gridy              = 0.04;         % grid spacing y [m]
cfg.mesh.type               = 'rectangular';% 'rectangular' or custom function_handle
cfg.mesh.forceIncludeCenter = true;         % force odd number of points to include center

% ROI
cfg.roi.Rx             = 0.3;      % ROI width [m]
cfg.roi.Ry             = 0.3;      % ROI height [m]
cfg.roi.DeltaX         = 0;        % ROI center offset x [m]
cfg.roi.DeltaY         = 0;        % ROI center offset y [m]
cfg.roi.tag            = "";       % optional identifier/tag (e.g. 'prop', 'airfoil')

% Processing
cfg.proc.CSMCalculus    = 0;       % 0=load, 1=compute
cfg.proc.DiagonalRemove = 1;       % remove CSM diagonal (0=keep, 1=remove)
cfg.proc.CW             = 0;       % coherence weighting (0=disabled, 1=enabled)
cfg.proc.PSFNorm        = 1;       % ROI spectra normalized by the ROI-integrated PSF (0=no, 1=yes)
cfg.proc.PSFCenter      = "mesh";  % unit source of the PSF: "mesh" (mesh centre) | "roi" (ROI centre)
cfg.proc.PSFSteering    = "phase"; % PSF steering: "phase" (phase-only, no flow, unit peak) |
                                   %   "monopole" (steering vectors of the map: Mach, amplitude)
                                   % "mesh" + "phase" = original PSF stored by CBF (default)
cfg.proc.ArrayReduction = 0;       % use mic subset (0=full array, 1=subset)
cfg.proc.MicSetting     = [];      % mic indices to keep (if ArrayReduction=1)
cfg.proc.BWCalculus     = 0;       % beamwidth computation (0=load BW.mat, 1=compute)
cfg.proc.BWField        = 0;       % field assumption (0=far field, 1=near field)
cfg.proc.HardWall       = 1;       % discount -6dB for wall-mounted array (1=on wall, 0=free)
cfg.proc.namingStyle    = 'compact';% 'compact' (default) | 'clean' | 'legacy'

% Compute
cfg.compute.use_gpu      = false;  % enable GPU acceleration
cfg.compute.gpu_device   = 1;      % GPU device index
cfg.compute.fallback_cpu = true;   % warn and fall back if GPU fails
cfg.compute.compressOutput = true; % false: uncompressed CBF/DBF files, much faster I/O, ~1.5x larger

% Plot
cfg.plot.DR            = 6;        % dynamic range [dB]
cfg.plot.MapColor      = 1;        % 0=gray, 1=autumn
cfg.plot.SaveMaps      = 2;        % 0=no, 1=pdf, 2=png, 3=eps, 4=fig, 5=svg, 6=all
cfg.plot.PlotMaps      = 0;        % display maps: 0=no, 1=yes
cfg.plot.PlotSpectrum  = 1;        % display spectrum: 0=no, 1=yes
cfg.plot.fLimits       = [0 20000];% frequency axis limits [Hz]
cfg.plot.PSDLimits     = [0 100];  % PSD axis limits [dB]
cfg.plot.SaveSpectrum  = 2;        % spectrum export format (same codes as SaveMaps)
cfg.plot.nOctave       = 0;        % octave band averaging (0=narrowband, 3=1/3oct, 12=1/12oct)
cfg.plot.xl            = [-0.5 0.5];% map x-axis display limits [m]
cfg.plot.yl            = [-0.5 0.5];% map y-axis display limits [m]
cfg.plot.ColormapLimit = 0;        % 0=[auto] or [lo hi] fixed limits
```

**Computed properties** (read-only, no need to set):

```matlab
cfg.freqResolution        % → SampleRate / nfft  [Hz]
cfg.freqVector            % → frequency vector filtered by fRange [Hz]
cfg.numberOfBlocks(N)     % → number of Welch blocks for N samples
```

---

## GPU Acceleration

GPU acceleration is disabled by default. To enable:

```matlab
cfg.compute.use_gpu    = true;
cfg.compute.gpu_device = 1;      % index from gpuDeviceCount
```

Requires the MATLAB **Parallel Computing Toolbox** and a CUDA-capable GPU.

The heaviest operations (multidimensional FFT and batched tensor products in the CSM estimation, steering vectors, PSF, beamforming loop) run on the GPU and results are gathered back to the CPU before saving. If the GPU is unavailable at runtime, a warning is issued and execution continues on CPU (`fallback_cpu = true`).

**Memory note:** the full steering vector `[M × Ngrid × Nf]` is never stored. Inside the beamforming loop, the steering vectors and the CSM slice are built for one batch of `saveBatch` frequencies at a time, and the PSF is released from memory right after being saved. GPU memory therefore scales with the batch size, not with the number of frequencies; reduce `saveBatch` if the GPU runs out of memory.

---

## Running the Tests

```matlab
addpath(fullfile(pwd, 'tests'));
test_checkpoint                                % file handling, resume, CBF and DBF
test_dipole_steering                           % dipole steering vector vs Liu et al. (2008)
test_psf_modes                                 % PSF normalization (PSFCenter, PSFSteering)
runtests('test_smart_naming')                  % output file naming
runtests('test_steering_and_cbf_verification') % steering vectors and CBF
runtests('test_synthetic_and_custom_freq')     % synthetic sources, custom frequencies
test_csm_build_e2e                             % CSM estimation, GPU and CPU
```

GPU comparisons are skipped automatically when no GPU is available.

---

## Contributing and Versioning

New methods are added as functions in `+acbeam/+algorithms/` that reuse the shared building blocks (`acbeam.io.Checkpoint`, `acbeam.csm.preprocess`, steering vectors). `acbeam.algorithms.cbf` is the reference implementation. See [CONTRIBUTING.md](CONTRIBUTING.md).

Development happens on short-lived branches merged into `main` through pull requests. Versions follow [Semantic Versioning](https://semver.org): PATCH for fixes, MINOR for new methods or features, MAJOR for incompatible changes to the API or to the output file format. Changes are recorded in [CHANGELOG.md](CHANGELOG.md).

---

## Development Status

acbeam is research software under active development. The 0.x series means that the public interfaces and the output file format may still change between releases, as recorded in [CHANGELOG.md](CHANGELOG.md).

| Component | Status |
|-----------|--------|
| CSM estimation, conventional beamforming (CBF), PSF normalization, ROI spectra | Verified against the reference implementation of Amaral et al. (2019) and cross-checked against Acoular |
| Dipole beamforming (`dbf`) and dipole steering vectors | Experimental (verified against Liu et al. 2008 simulations, not yet experimentally validated) |

The software is provided "as is", without warranty of any kind (see [LICENSE](LICENSE)). Users are responsible for verifying that the results are appropriate for their application.

---

## Citing acbeam

If you use `acbeam` in your research, please cite it using the Zenodo DOI and the metadata in [CITATION.cff](CITATION.cff) (GitHub shows it under *Cite this repository*):

- **All versions (Concept DOI):** [10.5281/zenodo.25810925](https://doi.org/10.5281/zenodo.25810925)
- **Version 0.1.0:** [10.5281/zenodo.25810926](https://doi.org/10.5281/zenodo.25810926)

The reference of the accompanying article will be added here once available.

---

## Authors

| Name | ORCID | Role |
|------|-------|------|
| Widmark Kauê Silva Cardoso | [0009-0002-3016-7023](https://orcid.org/0009-0002-3016-7023) | Developer |
| Filipe Ramos do Amaral | [0000-0003-1158-3216](https://orcid.org/0000-0003-1158-3216) | Co-developer |
| Tiago Barbosa de Araújo | [0000-0001-5749-2921](https://orcid.org/0000-0001-5749-2921) | Supervisor |
| André Valdetaro Gomes Cavalieri | [0000-0003-4283-0232](https://orcid.org/0000-0003-4283-0232) | Supervisor |

acbeam is developed by the FAATT Group (Flow, Aerodynamics, Aeroacoustics and Transition to Turbulence) at the Instituto Tecnológico de Aeronáutica (ITA), Brazil.

---

## Acknowledgments

We thank **C. C. Pagani Jr.** and **M. A. F. Medeiros** (University of São Paulo, USP São Carlos, Silent Aircraft Project), who first implemented this beamforming methodology.

The authors acknowledge the financial support provided by the São Paulo Research Foundation (FAPESP) under grant 2025/04580-9 (Engineering Research Center for Aerial Mobility of the Future, FLYMOV).

---

## References

- Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements in closed-section wind-tunnel beamforming experiments of acoustic sources distributed along a line. *Applied Acoustics*, 156, 336–350.

- Liu, Y., Quayle, A.R., Dowling, A.P. and Sijtsma, P. (2008). Beamforming correction for dipole measurement using two-dimensional microphone arrays. *The Journal of the Acoustical Society of America*, 124(1), 182–191.

- Sijtsma, P. (2010). Experimental techniques for identification and characterisation of noise sources. *NLR Technical Report* NLR-TP-2010-549.

- Welch, P.D. (1967). The use of fast Fourier transform for the estimation of power spectra. *IEEE Transactions on Audio and Electroacoustics*, 15(2), 70–73.

- Sarradj, E. (2012). Three-Dimensional Acoustic Source Mapping with Different Beamforming Steering Vector Formulations. *Advances in Acoustics and Vibration*, 2012.

---

## License

Copyright (c) 2026 Instituto Tecnológico de Aeronáutica (ITA). acbeam is free for academic and other non-commercial use, with or without modification, under the terms in [LICENSE](LICENSE). Modified versions that are redistributed publicly must remain available at no charge under the same terms. Commercial use is not granted by the license: for commercial licensing, contact the authors.

The license is adapted from the license of the [SPOD MATLAB code](https://github.com/SpectralPOD/spod_matlab). The file `+acbeam/+utils/readuff.m` (Primoz Cermelj, MATLAB File Exchange) keeps its original terms.