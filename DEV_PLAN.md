# ET-Instrument - Development plan

## 1. ETI-01 - Define detector and channel conventions

Specify configurations, channel labels, coordinate frames, sampling and spectral units.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 2. ETI-02 - Model instrumental noise and correlations

Implement and validate documented constituent noise and cross-spectral models, including covariance consistency.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 3. ETI-03 - Develop detector response and network observables

Define response functions and channel combinations with documented assumptions.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 4. ETI-04 - Qualify noise budgets and sensitivity

Compare reference spectra, covariance properties, channel responses and sensitivity diagnostics.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 5. ETI-05 - Deliver configurable simulation interfaces

Provide reproducible input/output fixtures, CLI and notebooks for signal and noise scenarios.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## Release sequence

1. Qualify the initial interface and independent synthetic fixtures.
2. Implement the domain-specific functionality and compare against documented references.
3. Integrate compatible dependency releases with contract tests.
4. Qualify Linux distribution artifacts and document limitations.

## Implementation sequence and acceptance

Own ET detector geometry, response, channel combinations, instrument noise, seismic/Newtonian coupling and sensitivity curves. Keep inference algorithms outside the instrument library.

Start with contracts and independently runnable synthetic fixtures. Implement model families in isolation; integrate only compatible interfaces. Run scientific reference comparisons separately from software checks.

| Checkpoint | Parent | Work | Acceptance evidence |
| --- | --- | --- | --- |
| ETI-01.1 | ETI-01 | Define ET configurations explicitly | Separate triangle and other supported designs, arm lengths, opening angles, channel orientations and approximation domains. Test geometry normalization. |
| ETI-02.1 | ETI-02 | Implement HF/LF constituent noise budgets | Track PSD versus ASD, noise contributions and assumptions; compare independently verified component and combined curves on matched grids. |
| ETI-02.2 | ETI-02 | Develop seismic and Newtonian noise models | Separate velocity/displacement spectra, Rayleigh and body-wave coupling, site geometry, detector depth and uncertainty. Test unit conversions and controlled parameter limits. |
| ETI-03.1 | ETI-03 | Develop network and null response | Implement explicit detector tensors and channel basis matrices. Test signal cancellation only within the model domain, including unequal and correlated detector noise. |
| ETI-04.1 | ETI-04 | Qualify spectral comparisons and sensitivity | Compare frequency overlap, power/amplitude ratios, interpolation domain and empty bands. Test reference calculation before adding horizon interfaces. |
| ETI-04.2 | ETI-04 | Separate correlation observables from sensitivity forecasts | Validate complex CSDs and coherence, distinguish instrument response from background overlap normalization; test positive semidefinite covariance and phase. |

Record the exact test command, input/model versions, expected quantities and tolerance rationale in the validation documentation. Mark a checkpoint complete only when its required evidence exists.

## Next cross-repository qualification gate

Execute the new domain-specific milestones listed in TODO.md in their
declared dependency order. Require numerical reference comparisons,
explicit observation/calibration/geometry metadata, and independent
simulation realizations before closing a parent milestone. Do not
treat the deterministic harmonic or illustrative correlated-noise
pilot as a qualified broadband astrophysical dataset.

## Native production gate

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated response and complex environmental/noise covariance to Rust, with independent C++ scientific/GPU kernels when needed. Preserve explicit site, geometry and reference-design metadata; no nominal-design substitutions.

1. Inventory validated reference kernels and boundary contracts.
2. Implement independent Rust production libraries and C++ scientific/GPU kernels by demonstrated need; expose safe PyO3/pybind11 adapters.
3. Compare against Python/reference physics using versioned constants, data, seeds and tolerances.
4. Measure parallel scaling, memory, deterministic CPU behavior and supported GPU/HPC execution through GW-Compute; preserve Linux-only qualification.

Python-only implementation is not production completion.

### ETI-01.2a / ETI-03.2a: bounded finite-arm geometric response

Use explicit per-Michelson Cartesian beam splitter and two end mirror
positions, a common frame and design identity. Adopt h(t-k.x/c) and the
first-minus-second differential fractional round-trip light-time observable.
Implement analytic transfer in Rust, validate against independent quadrature
along the outbound and inbound photon segments, including unequal arms and
nearly parallel GW propagation. Consume pinned GW-Core sky weights and
GW-Constants c; maintain a separate dimensionless physical response and a
fixed low-frequency normalized overlap. Accumulate the null amplitude before
squaring to avoid cancellation of CSD entries. Require native/Python
parity, 24x48 to 48x96 sky refinement, deterministic frequency-parallel CPU
execution and numeric output budget. Record the bounded 0-10 kHz pilot.
The historical ideal triangle does not establish current optical calibration.

### ETI-03.2d: cached frozen sky contraction

Store one dimensionless complex response per frequency/channel/sky/polarization
only within an explicit native cache budget. Use ordered sky/polarization
complex Fourier coefficients already normalized by the source model, with no
extra solid-angle factor, FFT gain or covariance eigenfactorization. Project
in native Rust, independently partition frequencies without reordering the
sky sum, preserve direct null amplitudes and wave phase. Compare against
independent photon-path quadrature and reject mismatched shape, nonfinite
values and insufficient native input/output budgets.
