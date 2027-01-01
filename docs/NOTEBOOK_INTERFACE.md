# Notebook interface

This page lists the ET-Instrument interfaces that scientific notebooks can use, the evidence available for them and what remains unqualified. Notebooks call these functions; they do not reimplement them.

## Installation

ET-Instrument has no published release. Pin a full commit SHA and record it with the notebook output:

```bash
git clone https://github.com/guillaumeboileaupro/ET-Instrument.git && cd ET-Instrument
git checkout <commit>
python -m pip install -r requirements-test.txt ".[spectral]" ./native/python
```

`requirements-test.txt` pins the compatible GW-Core commit. `./native/python` builds the Rust finite-arm response and needs a Rust toolchain. The C++ Newtonian-noise extension is built separately, as in the [CI workflow](../.github/workflows/ci.yml); this fixture does not use it. There is no silent fallback between backends.

## Reproducible evidence

```bash
python -m et_instrument.instrument_evidence results/et-instrument --seed 20270101
```

The command creates a new directory, prints the evidence and exits with status 1 if a check fails. It needs no network, about one second and 50 MB of memory. Without the Rust extension, add `--backend reference`; the native comparison and the normalized overlap are then absent.

| File | Content |
| --- | --- |
| `evidence.json` | Configuration, seed, software versions, check values with limits, null-channel measurements, file digests; schema `et-instrument/instrument-evidence/1` |
| `response.npz` | `frequency_hz`; dimensionless `detector_response` and `null_basis_response` (frequency, channel, channel); `normalized_overlap` |
| `noise.npz` | `constituent_strain_psd` (term, frequency, channel), `independent_strain_psd`, `displacement_psd` in m^2/Hz, complex `strain_per_m` (frequency, channel, field), `strain_csd`, `null_basis_csd` in Hz^-1 |
| `samples.npz` | First realization (sample, channel): `strain_samples`, `instrument_samples`, `environment_samples`; `displacement_samples` in m (sample, field) |

| Check | Limit | Meaning |
| --- | --- | --- |
| Low-frequency tensors | 1e-12 | The response at 0 Hz equals 2/5 of the contracted detector tensors |
| Static null response | 1e-12 | The null channel has no response at 0 Hz |
| Basis rotation | 1e-12 | The direct null-basis response equals the rotated detector response |
| Angular convergence | 1e-10 | Sky grids of 16 x 32 and 24 x 48 nodes agree |
| Native path oracle | 1e-12 | The Rust response equals a direct photon-path integral |
| Noise covariance oracle | 1e-12 | The complex CSD equals its elementwise expression, including delays and signs |
| Measured noise | 5 standard errors | Separately drawn instrument and environment records reproduce the complex CSD; 64 realizations |
| Measured coupling delays | 5 standard errors | The Gaussian score of each coupling delay is zero; this detects a wrong phase |
| Measured null noise | 5 standard errors | The null combination of the samples has the predicted noise power |

Matrix errors are relative to the largest element at each frequency. `measurements.null_to_active_response_power` reports how much signal response leaks into the null channel: it vanishes at 0 Hz and grows with frequency. Repeated runs in the same environment give identical files. Other NumPy, CPU or FFT versions can change the last digits, so compare values with tolerances and digests only within one environment.

## Supported interfaces

| Interface | Input | Output |
| --- | --- | --- |
| `finite_arm.StaticNetworkGeometry`, `historical_triangle` | Positions in m, explicit frame and design identity | Validated geometry with SHA-256 identity |
| `finite_arm.directional_response`, `isotropic_response` | Geometry, frequencies in Hz, direction or GW-Core sky nodes | Complex response; channel response matrix |
| `finite_arm.normalized_overlap` | Detector-basis response and its geometry | Overlap normalized by the long-wavelength response |
| `noise.sum_independent_psd`, `combine_independent_psd` | One-sided PSDs in the same unit | Sum; inverse-variance combination |
| `environmental_noise.DisplacementDriver`, `environmental_covariance` | Displacement PSD in m^2/Hz or velocity ASD; complex coupling in strain/m | Strain `SpectralMatrix` |
| `network_basis.triangle_basis_spectrum` | ET1, ET2, ET3 strain spectrum | D12, D123, N spectrum |

Conventions: channels are ordered `ET1, ET2, ET3`. The null basis is D12 = (ET1 - ET2)/sqrt(2), D123 = (ET1 + ET2 - 2 ET3)/sqrt(6) and N = (ET1 + ET2 + ET3)/sqrt(3). Spectra are one-sided per Hz with S_ij = E[X_i X_j*]; a positive delay multiplies X by exp(-2 pi i f delay). The response matrix multiplies the total strain PSD, summed over sky and polarizations. It is not the normalized overlap, which must not be used as a power transfer. Invalid input raises `ValueError`; a missing Rust extension raises `RuntimeError`.

## Qualification status and blockers

The evidence level is **numerical fixture**. The geometry is the ideal co-planar 10 km triangle with static bare Michelsons. The constituent spectra, environmental fields and couplings are assumed values chosen to exercise the code; they are not an ET noise budget or site data. All content is generated under GPL-3.0-only; no external data are used.

| Open item | Consequence for notebooks |
| --- | --- |
| ETI-01.2, ETI-03.2b, real geometry and optics | Do not present the ideal response as a site, ET2026a or cavity-calibrated response |
| ETI-02.1, constituent budgets | The three constituent terms are illustrative, not LF or HF design curves |
| ETI-02.2, ETI-02.3, environmental coupling | Site factors, per-test-mass coupling and their uncertainty are missing |
| ETI-04.1, sensitivity | No sensitivity, horizon or detection claim is supported |
| ETI-05, packaging | Pin commits; no wheel is published |

[Finite-arm validation](FINITE_ARM_VALIDATION.md) gives the wider response qualification and its limits.
