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
- Limitations: no finite-arm or baseline propagation model, no site-dependent seismic model, no HF/LF design curve validation or qualified site-noise predictions.

## Triangular network basis (ETI-03.1)

`network_basis` defines D12=(ET1-ET2)/sqrt(2),
D123=(ET1+ET2-2ET3)/sqrt(6), N=(ET1+ET2+ET3)/sqrt(3).
The corresponding detector tensors and full complex spectral matrix
are transformed using the common GW-Core contract. Tests verify
orthonormality and rotated tensor null cancellation (absolute tolerance
1e-14), unequal complex correlated noise, and the null PSD before and
after adding a co-located long-wavelength tensor signal. The spectral
comparison uses 1e-12 relative tolerance and 1e-15 absolute tolerance
for normalized synthetic inputs. The expected null noise is the sum
of all auto and cross powers divided by three, not zero.

No finite-arm, separated-site, HF/LF or physical seismic covariance
model is implied. The environmental covariance tests below cover coherence and distinguish
instrument noise from background overlap normalization.

## Environmental driver covariance (ETI-04.2)

On a matched frequency grid, the model uses C = diag(P) + sum_k S_k h_k h_k^H, with independent calibrated strain PSD P, displacement PSD S_k in m^2/Hz and complex strain/m transfer h_k. The resulting CSD is in strain squared per Hz. Tests compare independent direct outer products, signed complex phase and normalized coherence, positive eigenvalues, velocity ASD conversion and unequal channel powers. The direct covariance comparison uses relative tolerance 1e-14 and absolute tolerance 1e-59 for the small synthetic strain powers. In the triangular null channel an antisymmetric driver cancels while an in-phase common driver contributes three times its single-channel power. Both cases are tested against the analytic null noise.

This covariance describes supplied instrumental couplings, not an overlap reduction function (which instead normalizes the gravitational-wave response to a background). No site-dependent transfer, seismic prediction, Newtonian coupling model or SGWB sensitivity forecast is established. ETI-02.2 and ETI-04.1 remain open.

## Native ET reference-model qualification

[PR #6 CI 52422250426](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52422250426) and [post-merge CI 52422482055](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52422482055) passed C++20 standalone tests, pybind11 compilation and Python/native parity. The C++ library uses the header from GW-Constants commit 9fe32be. Tested body-wave f^-6 scaling and signed complex phase with independent numerical reference values; Rayleigh attenuation at several depths in 1-100 Hz and phase; SGWB physical tensor normalization, f^-3 scaling and triangular null eigenvector. The Python parity suite compares 1,024 frequencies, three P-wave fractions and four depths. Body-wave relative tolerance 2e-14; Rayleigh relative tolerance 2e-10 plus magnitude-scaled absolute tolerance to handle response zeros; SGWB relative tolerance 2e-14. Invalid grids, negative Omega and out-of-domain reference frequencies rejected. These are bounded mathematical and implementation tests, not measured site covariance or performance qualification. No finite-arm null leakage, xylophone budget, GPU or distributed execution is certified.

### Conditional coherent witness covariance

The native C++ API and explicit Python adapter
`et_instrument.witness_covariance.newtonian_network` accept latent velocity
mode factors B[f,w,q] in (m/s)/sqrt(Hz) and a caller-supplied complex
projection W[f,i,w] into ordered ET1/ET2/ET3. For a common single-mass
reference power transfer T(f), the strain covariance is
T(f) W B B^H W^H. Using independent mode factors preserves witness
correlations, signed cross phase, rank and cancellation; it does not
assume unrelated scalar sensor ASDs are coherent. Body-wave P fraction,
density, arm length and Rayleigh depth/gamma are explicit common model
parameters, not inferred from a site. A common scalar transfer cannot
model different Rayleigh depths or different local media per witness.
Independent body/Rayleigh populations can be added only when their latent
drivers are independent.

C++ contracts one projected mode at a time; it does not allocate a dense
witness-by-witness covariance. The standalone C++ test compares an exact
two-witness complex-phase and cancellation example. Python tests separately
compare direct dense covariance contraction, native/reference phases, PSD
and domain/shape rejections. STL/Python list conversion is not zero-copy.
This is a bounded conditional physical-model adapter, not calibrated ET
environmental noise or a full finite-arm site geometry qualification.

## Static finite-arm response qualification

See [finite-arm validation](FINITE_ARM_VALIDATION.md) for the ideal bare
Michelson model, its direct path-integral oracle, physical strain response
and normalized overlap conventions, and bounded scientific acceptance.
