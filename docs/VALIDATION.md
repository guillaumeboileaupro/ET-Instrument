# Validation

A Python reference implements co-located long-wavelength triangle tensors, strain contraction, independent PSD sums and calibrated-channel combinations, and velocity ASD conversion.

| Qualification | Evidence |
| --- | --- |
| Contract tests | Valid and invalid inputs, units, dimensions and schema compatibility. |
| Numerical checks | Explicit reference equations or calculations, independent fixtures and tolerances. |
| Integration | Versioned dependencies and reproducible end-to-end examples. |
| Performance | Input size, CPU/GPU model, wall time, peak memory, precision and scaling. |
| Release | Linux installation, artifact integrity and documented limitations. |

## Domain-specific checks

- ETI-01: Specify configurations, channel labels, coordinate frames, sampling and spectral units.
- ETI-02: Implement and validate documented constituent noise and cross-spectral models, including covariance consistency.
- ETI-03: Define response functions and channel combinations with documented assumptions.
- ETI-04: Compare reference spectra, covariance properties, channel responses and sensitivity diagnostics.
- ETI-05: Provide reproducible input/output fixtures, CLI and notebooks for signal and noise scenarios.

Scientific results and performance targets are not established by documentation or contract tests alone.

## Implemented numerical reference and current limitations

- ETI-01.1 / ETI-03.1: equilateral triangle only; the cyclic differential-arm tensor convention is tested against an orthogonal Michelson tensor, trace, symmetry, Frobenius norm squared 3/8, rotation and null cancellation to absolute tolerance 1e-14.
- ETI-02.1 / ETI-02.2: scalar same-unit independent PSD arithmetic and velocity-to-displacement conversion are tested against analytic values. Missing or nonfinite inputs are rejected.
- Reference: Eq. (4)-(6), [arXiv:2108.05108](https://arxiv.org/abs/2108.05108).
- Limitations: no finite-arm or baseline propagation model, no site-dependent seismic model, no correlated-noise combination and no HF/LF design curve validation.
