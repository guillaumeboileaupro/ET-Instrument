# Validation

The scientific requirements and interface design are defined. Model implementations and physical validation are planned.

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
