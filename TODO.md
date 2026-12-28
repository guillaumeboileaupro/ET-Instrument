# ET-Instrument - Backlog

- [ ] **ETI-01 - Define detector and channel conventions**: Specify configurations, channel labels, coordinate frames, sampling and spectral units.
- [ ] **ETI-02 - Model instrumental noise and correlations**: Implement and validate documented constituent noise and cross-spectral models, including covariance consistency.
- [ ] **ETI-03 - Develop detector response and network observables**: Define response functions and channel combinations with documented assumptions.
- [ ] **ETI-04 - Qualify noise budgets and sensitivity**: Compare reference spectra, covariance properties, channel responses and sensitivity diagnostics.
- [ ] **ETI-05 - Deliver configurable simulation interfaces**: Provide reproducible input/output fixtures, CLI and notebooks for signal and noise scenarios.

## Implementation checkpoints

Complete these checkpoints within their parent tasks; keep the parent open until its acceptance checks are satisfied.

- [ ] **ETI-01.1 - Define ET configurations explicitly**: Separate triangle and other supported designs, arm lengths, opening angles, channel orientations and approximation domains. Test geometry normalization.
- [ ] **ETI-02.1 - Implement HF/LF constituent noise budgets**: Track PSD versus ASD, noise contributions and assumptions; compare independently verified component and combined curves on matched grids.
- [ ] **ETI-02.2 - Develop seismic and Newtonian noise models**: Separate velocity/displacement spectra, Rayleigh and body-wave coupling, site geometry, detector depth and uncertainty. Test unit conversions and controlled parameter limits.
- [x] **ETI-03.1 - Develop network and null response**: Implement explicit detector tensors and channel basis matrices. Test signal cancellation only within the model domain, including unequal and correlated detector noise.
- [ ] **ETI-04.1 - Qualify spectral comparisons and sensitivity**: Compare frequency overlap, power/amplitude ratios, interpolation domain and empty bands. Test reference calculation before adding horizon interfaces.
- [x] **ETI-04.2 - Separate correlation observables from sensitivity forecasts**: Validate complex CSDs and coherence, distinguish instrument response from background overlap normalization; test positive semidefinite covariance and phase.

## Current implementation evidence

- ETI-01.1, ETI-02.1, ETI-02.2, ETI-03.1: A Python reference implements co-located long-wavelength triangle tensors, strain contraction, independent PSD sums and calibrated-channel combinations, and velocity ASD conversion. See [validation](docs/VALIDATION.md). Checkpoints remain open for the outstanding acceptance criteria.

- ETI-03.1: Complex covariance transformation verified in the explicit channel basis. See `tests/test_network_basis.py` and [validation](docs/VALIDATION.md).

- ETI-04.2: Complex covariance, coherence, positive semidefiniteness and null noise have independent analytic tests for supplied displacement-to-strain couplings. See [validation](docs/VALIDATION.md). Site-specific physical models and sensitivity forecasts remain open.

- Implemented published single-mass body-wave and Rayleigh velocity-CSD operators and physically normalized long-wavelength ET SGWB covariance; actual calibration and site reference comparison remain open.

## Observation and spectral qualification checkpoints

- [x] Implement checksum-verified external design-curve loading with explicit strain ASD/PSD convention, selected columns and no extrapolation; verify conversion and domain on a numerical unit test (`tests/test_design_curve.py`).
- [ ] Obtain and verify the historical ET-D 2011 xylophone reference for reproduction of [arXiv:2205.00416](https://arxiv.org/abs/2205.00416). Independently identify the current [ET2026a](https://gitlab.et-gw.eu/pub/et-sensitivity-curves) geometry and per-interferometer calibration. Keep both versions distinct.
- [ ] Generate short independent X/Y/Z strain records on a declared FFT band; compare individual periodograms, ensemble auto/CSD and normalized null channel. Qualify separately the environmental velocity-to-strain coupling using [arXiv:2206.06809](https://arxiv.org/abs/2206.06809); measured seismometer velocity is not ET strain.
