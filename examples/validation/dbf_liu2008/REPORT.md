# DBF steering vector: normalization fix and validation against Liu et al. (2008)

Date: 2026-12-03 · Branch: `fix/dbf-dipole-normalization` · Files: `+acbeam/+steering/dipole.m`, `tests/test_dipole_steering.m`, `examples/validation/dbf_liu2008/`

## 1. Summary

The dipole steering vector used by `acbeam.algorithms.dbf` had two defects:

1. **Normalization.** The dimensional dipole term DPL = −iω n·∇(Δtₑ) was multiplied onto the monopole steering vector *after* the monopole normalization. The DBF level was therefore scaled by about (ω/c)² (+43 dB at 8 kHz) and depended on the dipole orientation, so Y and Z dipoles of equal strength gave levels about 40 dB apart.
2. **Flow direction.** The gradient ∇(Δtₑ) assumed a flow towards +x of the array coordinates, while `acbeam.steering.monopole` uses `Mach > 0` for a flow towards −x. Dipoles normal to the flow were not affected. A dipole along the flow (X dipole, drag) was modelled with the wrong field.

The corrected steering vector uses a dimensionless directivity and normalizes the full dipole vector in the form of Sijtsma. It reproduces the D-Beam/M-Beam differences of Liu et al. (2008), Tables II and V, within 0.02–0.74 dB, apart from one case discussed in Sec. 5.2. Y and Z dipoles of equal strength now give the same level (difference 0.006 dB).

## 2. Formulation

For a compact dipole of strength a and axis l = l n in a uniform flow M, the far-field pressure is (Liu et al. 2008, Eqs. 13–17)

p_m = a e^{−iωΔtₑ} / (4π r_α) · [iω l · ∇(Δtₑ)],

r_α = √((M·r)² + β²|r|²), β² = 1 − |M|², ∇(r_α) = [(M·r)M + β² r]/r_α, ∇(Δtₑ) = [−M + ∇(r_α)]/(c β²),

with r = x_m − ξ. Liu et al. define the dipole characteristic term DPL = −iω l·∇(Δtₑ) (Eq. 18), use the dipole transfer vector g ∝ e^{−iωΔtₑ} DPL/(4π r_α l) (Eq. 26), and "proceed as normal" with the conventional estimator A = g* C g / |g|⁴ (Eq. 24). The normalization is thus applied to the **complete** dipole vector.

## 3. Previous implementation and why it failed

The pre-fix code computed

h_old = DPL ∘ h_mono,  h_mono = g_mono / Σ_m A_m,  g_mono = A e^{−iω(tₑ−t₀)},  A = R_on/R_mn.

Write the dipole field as p = s · (D ∘ g_mono), where D = i c n·∇(Δtₑ) is the dimensionless directivity (D = cos θ at M = 0) and s is the pressure at the reference distance R_on in the direction of maximum radiation. Since DPL = −(ω/c) D,

b_old = h_oldᴴ C h_old = (ω/c)² |s|² · (Σ_m |D_m|² A_m² / Σ_m A_m)².

This has two consequences:

- **Dimensional scaling.** The factor (ω/c)² adds 20 log₁₀(ω/c) to the level: +43.3 dB at 8 kHz and +31.3 dB at 2 kHz (c = 343 m/s). The DBF level is neither a pressure nor comparable with CBF.
- **Orientation dependence.** The factor (Σ|D|²A²/ΣA)² is the squared array mean of |D|². For a Z dipole under the array |D| ≈ 1. For a Y dipole the array sits close to the nodal plane and |D| is small, so the level drops by tens of dB. Liu et al. show the opposite behaviour: the D-Beam recovers the same level for both orientations (Table II).

A natural alternative, keeping the monopole normalization of Amaral et al. (2019) but applying it to the full dipole vector, h = g/Σ|g_m|, does not work either:

b_Amaral = |s|² · (Σ|D|²A² / Σ|D|A)².

The bias is now the ratio mean(|D|²)/mean(|D|), which is small when |D| varies strongly across the array (Y dipole). The D-Beam then collapses onto the M-Beam (column *Amaral form* in Table 2 below).

## 4. Correction

`acbeam.steering.dipole` now computes

g = D ∘ g_mono,  D_m = i c n·∇(Δtₑ)_m,

and normalizes the full vector so that a dipole field p = s g gives b = |s|² exactly:

| Diagonal removal | Normalization |
|---|---|
| off | h = g / Σ_m \|g_m\|² |
| on  | h = g / √((Σ_m \|g_m\|²)² − Σ_m \|g_m\|⁴) |

The DBF level is the squared pressure that the dipole produces at the reference distance R_on (grid point to array origin), in its direction of maximum radiation. For a dipole radiating normal to the array this is close to the CBF level, as in Liu et al.

The flow vector is M = [−Mach, 0, 0] in the array coordinates, the same convention as `acbeam.steering.monopole`. In the wind-tunnel frame, after the `flipX` of `acbeam.results.map`, this is a flow from −x to +x. The 1×3 `Mach` input of the old function was removed because `acbeam.config` only accepts a scalar Mach number.

`normalized=false` now returns g = D ∘ g_mono (dimensionless) instead of DPL ∘ g_mono.

## 5. Validation

### 5.1 Unit tests (`tests/test_dipole_steering.m`)

The tests compare against an independent implementation of Liu et al. Eqs. (13)–(17), with a 36-microphone spiral, Mach = 0.117, f = 4 kHz and a source off the array axis.

| Test | Result |
|---|---|
| Field shape: p./g constant over the array, X, Y and Z dipoles | spread ≤ 1.5·10⁻¹⁴ |
| Level: b = \|s\|² at the source, DR off and on, X, Y, Z | error ≤ 6.7·10⁻¹⁶ |
| Mach = 0: \|D\| = \|cos θ\| | error ≤ 3.3·10⁻¹⁶ |
| Peak of the DBF map at the source (5 mm grid) | Y, Z: 0 mm; X: 5 mm (one grid step) |
| GPU vs CPU | relative difference 4.2·10⁻¹⁴ |

With the previous code the shape test failed for the X dipole: the relative standard deviation of |p./g| over the array was 3.0, i.e. 300 %. Y and Z passed, as expected from Sec. 1.

The one-step offset of the X dipole peak is a property of any level-exact normalization: b(ξ) = |gᴴp|²/|g|⁴ peaks at the source only if |g| varies slowly with the scan point. Near the nodal plane of the dipole, |g| changes quickly with x. This is the same trade-off between correct level and correct location as for monopole steering vectors (Sarradj 2012).

### 5.2 Reproduction of Liu et al. (2008), Tables II and V

The script is `reproduce_liu2008_tables.m`. Its setup:

- **Arrays:** the 48-microphone HF and LF arrays are representative logarithmic spirals with the apertures of the Markham wind-tunnel arrays (after Shin et al. 2007), not the exact layouts.
- **Grid:** 2.5 mm, ±0.25 m around the source.
- **CSM:** full, without diagonal removal, as in Liu et al.
- **Table II:** one compact dipole, l = 2 mm, M = 0.1; HF array at 8000 Hz, LF array at 2000 Hz.
- **Table V:** 11 incoherent dipoles along a 10 cm wire, at the Table IV centres:
  - HF: 6300 Hz, U = 40 m/s;
  - LF: 3150 Hz, U = 20 m/s.

ΔS = S_D-Beam − S_M-Beam (peak levels, dB):

| Case | Liu et al. | acbeam (fixed) | pre-fix | Amaral form |
|---|---|---|---|---|
| Tab. II, HF, Y | 21.56 | 25.79 | 28.13 | 6.29 |
| Tab. II, HF, Z | 0.20 | 0.08 | 43.30 | 0.00 |
| Tab. II, LF, Y | 14.39 | 15.13 | 23.73 | 4.48 |
| Tab. II, LF, Z | 2.19 | 2.17 | 30.33 | 0.16 |
| Tab. V, HF, Z | 0.24 | 0.13 | 41.18 | 0.01 |
| Tab. V, HF, Y | 4.57 | 4.64 | 37.34 | 0.02 |
| Tab. V, LF, Z | 2.16 | 2.22 | 34.27 | 0.21 |
| Tab. V, LF, Y | 7.22 | 6.77 | 30.56 | 1.00 |

Further checks against Table II:

- **Equal levels for Y and Z dipoles.** Liu et al. give 79.11 vs 79.12 dB (HF) and 61.10 vs 61.12 dB (LF). acbeam gives −28.157 vs −28.163 dB (HF) and −40.205 vs −40.205 dB (LF).
- **Frequency scaling.** The D-Beam level of Liu et al. falls by 18.0 dB from 8000 to 2000 Hz in 1/3-octave bands: 12.0 dB from ω² and 6.0 dB from the bandwidth. acbeam, per frequency bin, falls by 12.04 dB = 20 log₁₀ 4.

Absolute levels are not compared. Liu et al. give them at 1/√(4π) m in 1/3-octave bands, and acbeam gives them at R_on per bin.

**Remaining differences.**

- **Tab. II, HF, Y (25.8 vs 21.6 dB).** Here the D-Beam level is correct (it equals the Z-dipole level). The difference comes from the M-Beam peak: for a Y dipole it is a pair of lobes produced by cancellation across the nodal plane, and its value depends strongly on the exact microphone layout. Summing the 1/3-octave band, with 16 bins of 117.2 Hz, gives the same 25.7 dB, so the difference is not a narrow-band artifact. The representative HF array is the most likely cause.
- **Tab. II, LF, Y (15.13 vs 14.39 dB) and Tab. V, LF, Y (6.77 vs 7.22 dB).** The cause is the same, with a smaller effect.
- **Peak offsets for the Y wire.** The D-Beam peak is 57.5 mm (HF) and 22.5 mm (LF) from the wire centre. The wire is normal to the scan plane, so 10 of its 11 incoherent dipoles lie outside the plane. In addition, the level-exact normalization moves the peak (Sec. 5.1).

## 6. Remarks

- `cfg.proc.DiagonalRemove` is `true` by default. `acbeam.algorithms.dbf` removes the CSM diagonal and the steering vector uses the matching normalization, so the two are consistent. When the CSM is beamformed outside `dbf`, the normalization must match the CSM that is used.
- The monopole steering vector (`acbeam.steering.monopole`, Amaral et al. 2019 normalization) was not changed. Following Sec. 3, it gives b = |s|² (Σ A² / Σ A)² for a monopole field, which is exact only for A = 1. This affects CBF levels slightly and is a separate question, not addressed here.
- Production pipelines (`installed-propeller-analysis`) use CBF only and are not affected by this change.

## 7. Reproduce

```matlab
addpath('/path/to/acoustic-beamforming');
addpath(fullfile(pwd, 'tests'));
test_dipole_steering
cd examples/validation/dbf_liu2008
T = reproduce_liu2008_tables();
```

## References

- Amaral, F. R., Pagani Jr., C. C. and Medeiros, M. A. F. (2019). Improvements in closed-section wind-tunnel beamforming experiments of acoustic sources distributed along a line. *Applied Acoustics* 156, 336–350.
- Liu, Y., Quayle, A. R., Dowling, A. P. and Sijtsma, P. (2008). Beamforming correction for dipole measurement using two-dimensional microphone arrays. *J. Acoust. Soc. Am.* 124(1), 182–191.
- Sarradj, E. (2012). Three-dimensional acoustic source mapping with different beamforming steering vector formulations. *Advances in Acoustics and Vibration* 2012.
- Shin, H.-C., Graham, W. R., Sijtsma, P., Andreou, C. and Faszer, A. C. (2007). Implementation of a phased microphone array in a closed-section wind tunnel. *AIAA J.* 45, 2897–2909.
- Sijtsma, P. (2004). Experimental techniques for identification and characterisation of noise sources. In *Advances in Aeroacoustics and Applications*, VKI Lecture Series 2004–05.
