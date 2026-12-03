# acbeam — Acoustic Beamforming Library for MATLAB

A reusable MATLAB library for conventional frequency-domain acoustic beamforming with microphone arrays. Designed to be installed once and used across multiple projects without copying code.

---

## Table of Contents

- [Overview](#overview)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Pipeline](#pipeline)
- [Library Structure](#library-structure)
- [Configuration Reference](#configuration-reference)
- [GPU Acceleration](#gpu-acceleration)
- [References](#references)

---

## Overview

`acbeam` computes acoustic source maps from microphone array measurements using the **Conventional Beamforming (CBF)** method in the frequency domain. The method estimates the acoustic power spectral density at each point of a scan plane by steering the array toward that point and filtering the measured Cross-Spectral Matrix (CSM).

The library is organized as a MATLAB package (`+acbeam`) with sub-packages for each processing stage. It is designed to be a reusable dependency — installed once, used from any project folder without copying files.

**Key features:**
- Fast multidimensional CSM computation via cuFFT and batched tensor GEMM (`pagemtimes`) with strict upper-triangular Hermitian projection (>30x GPU speedup)
- Generalized raw time-series input from any data acquisition system (NI, B&K, SCADAS, custom DAQ, synthetic) or direct memory matrix (`data=raw_data`)
- Dedicated SCADAS/Siemens file reader utility (`acbeam.utils.read_scadas`)
- Vectorized steering vector with convective correction (Mach number)
- PSF normalization and coherence-based array shading
- GPU acceleration via `gpuArray` with automatic CPU fallback
- Partial file I/O via `matfile` — processes large datasets without loading everything into RAM
- Batch frequency writes for safe interruption/resumption

---

## Installation

Clone or download the repository to a fixed location on your machine:

```bash
# Windows
git clone https://github.com/FATT-Group/acoustic-beamforming.git C:/libs/acbeam

# Linux / macOS
git clone https://github.com/FATT-Group/acoustic-beamforming.git ~/libs/acbeam
```

Then run `install.m` **once** in MATLAB to register the library path:

```matlab
cd C:/libs/acbeam   % or cd ~/libs/acbeam on Linux/macOS
install
```

After that, MATLAB remembers the path across sessions. No need to run `install` again unless you reinstall MATLAB.

### Linux and macOS Note (Persistent Path Permissions)

On Linux and macOS, running `savepath` without root privileges may fail (`savepath returned 1`) because the default system `pathdef.m` inside `/usr/local/MATLAB/...` is read-only. Consequently, MATLAB may "forget" the library path between sessions.

To persist the path across sessions for your user without needing administrator privileges:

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

**To update the library:**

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
    A([fa:fa-file run_file.mat\nRaw microphone data]) --> B
    C([fa:fa-sliders cfg\nacbeam.config]) --> B
    D([fa:fa-microphone array\nMic positions M×3]) --> B

    subgraph PRE [Pre-computation — once per measurement campaign]
        B[acbeam.csm.build\nCSM M×M×Nf]
        E[acbeam.mesh.build\nScan plane grid] --> F
        F[acbeam.steering.monopole\nSteering vectors M×Ngrid×Nf] --> G
        G[acbeam.array.psf\nPSF Ny×Nx×Nf] --> H
        H[acbeam.array.beamwidth\nBW per frequency]
    end

    subgraph LOOP [Frequency loop k = 1…Nf]
        I[acbeam.csm.load\nCSM_k M×M] --> J
        J{DiagonalRemove?} -->|yes| K[acbeam.csm.diagRemove]
        J -->|no| L
        K --> L{CW?}
        L -->|yes| M[acbeam.csm.coherenceWeighting\nweight M×1]
        L -->|no| N
        M --> N[acbeam.algorithms.cbf\nb_k = h† CSM_k h]
        N --> P[Write to matfile\nbatch every N freqs]
    end

    subgraph POST [Post-processing]
        Q[acbeam.results.map\nLoad map, convert to dB, plot]
        R[acbeam.results.spectrum\nIntegrate over ROI, apply PSF normalization → S f]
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

To compute this double summation over all off-diagonal products efficiently (reducing the complexity from $\mathcal{O}(M^2)$ to $\mathcal{O}(M)$, `acbeam` uses the following algebraic identity:

$$ \sum_{m \neq m'} A_m A_{m'} = \left(\sum_{m=1}^M A_m\right)^2 - \sum_{m=1}^M A_m^2 $$

In MATLAB:
```matlab
norm = sqrt(sum(A, 1).^2 - sum(A.^2, 1));
```

This normalization is applied natively to the steering vector when generating it. This simplifies the conventional beamforming calculation inside the loop of `+acbeam/+algorithms/cbf.m` to the standard formulation:

$$ b_n(f) = \mathbf{h}_n(f)^H \mathbf{CSM}(f) \mathbf{h}_n(f) $$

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
    │   └── dbf.m                   Dipole Beamforming, fixed orientation (not yet validated)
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
cfg.proc.PSFNorm        = 1;       % PSF normalization (0=mesh center, 1=ROI center)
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

% Plot
cfg.plot.DR            = 6;        % dynamic range [dB]
cfg.plot.MapColor      = 1;        % 0=gray, 1=hot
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

The heaviest operations (multidimensional FFT and batched tensor outer products in CSM build, steering vector computation, PSF, CBF inner loop) all transfer data to GPU before computation and gather results back to CPU before saving. If the GPU is unavailable at runtime, a warning is issued and execution continues on CPU (`fallback_cpu = true`).

**Memory note:** the steering vector `H [M × Ngrid × Nf]` is kept on CPU and loaded slice-by-slice inside the beamforming loop to avoid saturating GPU VRAM. The GPU loop in `cbf.m` processes frequencies in batches via `pagemtimes` for maximum throughput.

---

## Authors

| Name | ORCID | Role |
|------|-------|------|
| Widmark Kauê Silva Cardoso | [0009-0002-3016-7023](https://orcid.org/0009-0002-3016-7023) | Developer |
| Filipe Ramos do Amaral | [0000-0003-1158-3216](https://orcid.org/0000-0003-1158-3216) | Supervisor |

---

## Acknowledgments

> *"If I have seen further, it is by standing on the shoulders of giants."* — Sir Isaac Newton

This library builds upon, adapts, and modernizes the acoustic beamforming codebase originally developed at the **University of São Paulo (USP São Carlos) — Silent Aircraft Project**. 

The foundational implementation by **C. C. Pagani Jr.** and **M. A. F. Medeiros** (`MainCode_r2021`, `CSMFast_r2021`, `BeamwidthCalculus_r2021`, etc.) served as the cornerstone and inspiration for the modular architecture, convective flow corrections, and signal processing pipeline implemented in this package.

We also acknowledge the support and funding provided by the **São Paulo Research Foundation (FAPESP)**.

---

## References

- Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements in closed-section wind-tunnel beamforming experiments of acoustic sources distributed along a line. *Applied Acoustics*, 156, 336–350.

- Amaral, F.R., et al. (2018). Slat noise from an MD30P30N airfoil at extreme angles of attack. *AIAA Journal*, 56(3), 964–978.

- Brooks, T.F. and Humphreys, W.M. (2006). A Deconvolution Approach for the Mapping of Acoustic Sources (DAMAS) determined from phased microphone arrays. *Journal of Sound and Vibration*, 294, 856–879.

- Sijtsma, P. (2010). Experimental techniques for identification and characterisation of noise sources. *NLR Technical Report* NLR-TP-2010-549.

- Welch, P.D. (1967). The use of fast Fourier transform for the estimation of power spectra. *IEEE Transactions on Audio and Electroacoustics*, 15(2), 70–73.

- Sarradj, E. (2012). Three-Dimensional Acoustic Source Mapping with Different Beamforming Steering Vector Formulations. *Advances in Acoustics and Vibration*, 2012.

---

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.