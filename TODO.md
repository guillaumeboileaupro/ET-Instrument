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

### First bounded ET strain experiment

`scripts/strain_noise_pilot.py` uses the external combined LF/HF ASD column of the historical ET-D curve. The 3,000 frequency/ASD pairs in [gwfast ET-0000A-18](https://github.com/CosmoStatGW/gwfast/blob/master/psds/ET-0000A-18.txt) (SHA-256 `6060d0c500108841f25bc4d16feb47eaca791597e1d0dfb7752531dbe5f74736`) equal the first/last columns of [kuibit ETD.dat](https://github.com/Sbozzolo/kuibit/blob/master/kuibit/data/ETD.dat). The original ET archive could not be retrieved; the mirror documentation and file header have differing archive identifiers. No original-source verification is claimed. The curve is used without additional geometry scaling, with explicit log-linear PSD interpolation and a 3-100 Hz band.

32 independent records, 16,384 samples/channel at 256 Hz, 64 s, 393,216 bytes per three-channel strain record. Mean ensemble periodogram/model ratios for ET1/ET2/ET3/N were 1.000738, 1.004710, 1.002662, 1.001732. Normalized mean ET1/ET2 cross-power: -0.000658 + 0.000434 i. Discrete mean-square closure was checked for each record. This is a noise-only internal-consistency experiment, not full ET-D reproduction or current design validation.

Run `python -m pip install -r requirements-pilot.txt -e ".[spectral]"` and `python scripts/strain_noise_pilot.py /path/to/ET-0000A-18.txt`. The external source file and generated time series are not included.

### Next ET geometry and noise qualification

- [x] **ETI-05.1a**: Short independent historical ET-D mirror noise realization pilot, including complex CSD and normalized null; this covers internal spectral normalization only, with source identity limits above.
- [ ] **ETI-01.2 / ETI-03.2**: Implement and independently test finite-arm and physically separated vertex/beam-splitter response for an explicitly sourced ET geometry. Recover the co-located limit and quantify complex null-channel response versus frequency and direction. Keep ET2026a alternative designs separately identified.
- [ ] **ETI-02.3**: Assemble calibrated full complex detector covariance from separately identified environmental witness channels, per-test-mass coupling and geometry; validate phases, units and PSD admissibility using independent signal/noise fixtures. Single-mass coupling is not a site covariance.
- [ ] **ETI-04.3**: Cross-check response-normalized SGWB CSD with the conventions of arXiv:2205.00416v3 Eq. 11 and arXiv:2206.06809; pass zero-signal, long-wavelength and non-identical covariance tests. Do not mix normalized ORF and physical response.
- [ ] **ETI-05.1b**: Make calibrated strain ensembles available through GW-Core provenance metadata, with curve/source identities, channel and geometry version, band and segment window. Supply distinct noise-only, signal-only and mixed inputs for ET-Classical; separate illustrative correlation experiments from measured site evidence.

## Native-first architecture correction

- [ ] **Native production gate**: Port calibrated response and complex environmental/noise covariance to Rust, with independent C++ scientific/GPU kernels when needed. Preserve explicit site, geometry and reference-design metadata; no nominal-design substitutions. Record owned native API, shared data schema, independent scientific parity, Linux build, parallel CPU and bounded-memory measurements. Qualify CUDA/ROCm and distributed execution by workload; do not close this gate on documentation or Python-only tests.
- [ ] **Constants and configuration gate**: Audit all physical literals and consume versioned GW-Constants where applicable; retain explicit configuration, reference fixtures and historical parameter sets; test unit and binary64 parity.

- [x] Replace audited production physical literals with GW-Constants 9fe32be; unchanged nominal model choices and independent test values. Verify remaining literals as model inputs or dedicated reference cases.

- [x] **Native ET reference-model checkpoint**: Standalone C++20 body-wave and Rayleigh single-mass complex velocity-to-strain couplings and co-located SGWB matrix, with explicit pybind11 adapter and pinned GW-Constants header. Independent normalization, invalid-domain and native/Python tests passed in [CI 52422250426](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52422250426) and after merge. Full site covariance, physically separated finite-arm response, Rust orchestration, GPU and distributed qualification remain open.

- [x] **ETI-02.3a - Conditional coherent witness covariance**: C++20 mode projection through common body/Rayleigh reference power transfer, physically calibrated velocity factors and explicitly supplied dimensionless complex witness geometry; test signed phase, zero/cancellation, PSD and independent Python matrix-contraction parity. Distinct test-mass transfer functions, calibrated site witness factors and independently validated actual geometry remain open.

Evidence: [CI 52483203590](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52483203590), standalone C++ test and 23 Python/native tests passed, including explicit coherent cancellation, independent covariance contraction and native/Python model parity. [ET-Classical #7](https://github.com/guillaumeboileaupro/ET-Classical/pull/7) consumes this C++ model. The site covariance checkpoint remains open.

### Finite-arm geometric response

- [x] **ETI-01.2a / ETI-03.2a**: Qualify the Rust bare-Michelson round-trip model on the explicit historical ideal triangle and unequal-arm fixtures. Shared GW-Core sky/frame, physical total-strain response and distinct normalized overlap; verify direct path integrals, angular refinement, cyclic low-frequency limit, direct null leakage, translation and polarization invariance, worker parity and bounded numeric output.
Evidence: [CI 52542268625](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52542268625), all three jobs passed, native path oracle maximum auto-scaled error 5.634e-15, sky refinement maximum 1.879e-14, bitwise 1/4-worker parity. See [measurements and limitations](docs/FINITE_ARM_VALIDATION.md). Parent geometry/response and optical/site qualification remain open.

- [ ] **ETI-03.2b**: Independently qualify actual optical cavity, readout/calibration and site geometry for each historical/current ET configuration. Do not equate ideal fractional-arm light-time response with calibrated ET HF/LF data.
- [ ] **ETI-03.2c / ETI-04.3a**: Use the finite-arm physical response and pinned GW-Cosmology total-strain model in ET-Cosmology, without using the normalized ORF as a detector power transfer. Measure signal-only and mixed CSD, including direct null-channel power.

- [x] **ETI-03.2d**: Qualify a bounded Rust frozen sky transfer cache and direct complex contraction of independently supplied sky/polarization Fourier coefficients. Preserve ordered phase and direct null basis; verify independent photon-path oracle, unequal arms, all-zero inputs, strict dimensions/byte limits and worker identity. Actual stochastic source generation belongs to ET-Cosmology.

Evidence: [CI 52573425599](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52573425599) passed. CI 52573425599 passed all three jobs. The Rust-response job passed the standalone cache/budget test and all 32 Python tests (C++ checks intentionally skipped in this job), including arbitrary complex coefficient/path-oracle agreement and bitwise preparation/projection worker parity. The integrated ensemble pilot belongs to ET-Cosmology.
