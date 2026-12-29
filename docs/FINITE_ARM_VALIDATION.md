# Finite-arm response - ideal static Michelson

## Domain and convention

The historical equilateral 10 km fixture uses the triangle design parameter
from GW-Constants (not a current ET2026a or as-built site assertion). See
[Branchesi et al., arXiv:2303.15923v2](https://arxiv.org/abs/2303.15923v2)
for the reference configuration and design alternatives. Each Michelson
has its own vertex r and end mirrors, specified in one Cartesian frame.
The geometry is static; no Earth rotation, relativistic corrections,
Fabry-Perot response, control loops, HF/LF transfer or calibrated site
coordinates are modeled.

Use h(t-k.x/c) and time convention exp(+2*pi*i*f*t), with k the
propagation direction and a right-handed polarization frame (u,v,k).
For arm unit vector a and length L, tau=L/c, mu=k.a, x=2*pi*f*tau.
The normalized simple-Michelson photon round-trip transfer, referred to
reception at the beam splitter, is

```text
T = exp(-2*pi*i*f*k.r/c) / 2 *
    [ sinc(x*(1-mu)/2)*exp(-i*x*(3+mu)/2)
    + sinc(x*(1+mu)/2)*exp(-i*x*(1+mu)/2) ]
```

where sinc(y)=sin(y)/y. This is obtained by integrating the plane wave
along the two flat-space photon paths; see
[Rakhmanov, Romano and Whelan, arXiv:0808.3805](https://arxiv.org/abs/0808.3805),
Eqs. 10-19 (bare Michelson; optical cavities treated separately there).
At path coordinate s in [0,L] from the vertex, the outbound time is
t-2*tau+s/c and inbound time is t-s/c. The independent Python reference
integrates those phases numerically, not the analytic sinc expression.

F+ = ((a_plus dot u)^2 - (a_plus dot v)^2)*T_plus/2 minus the corresponding
negative-arm term; Fx uses twice the product of the two projections.
The two arms are independently normalized by their lengths: unequal arms
mean differential fractional arm length, not an uncalibrated phase
difference. Native output is complex128, polarizations ordered +,x.

For total one-sided strain PSD S_h summed over sky and both polarizations,
the isotropic dimensionless network response is

```text
R_ij(f) = sum_d w_d/(8*pi) * sum_p F_i^p(f,d) conj(F_j^p(f,d))
C_ij(f) = S_h(f)*R_ij(f)
```

As f approaches zero, R_ij=(2/5) D_i:D_j. The ideal cyclic 60-degree
triangle has R_ii=3/20, R_ij=-3/40 for i!=j. The normalized overlap
gamma divides by the geometric mean of the fixed low-frequency auto
responses, not the finite-frequency auto responses. It is not R.
With S_h=3*H0^2*Omega/(2*pi^2*f^3), this recovers the normalization used
in the long-wavelength ET covariance (see
[Janssens et al., arXiv:2205.00416v3](https://arxiv.org/abs/2205.00416v3)).
No additional 60-degree scaling is warranted.

The D12,D123,N basis uses the existing orthonormal transform. In native
null-basis mode, transform the complex directional amplitudes before
forming outer products; do not recover tiny null power by subtracting
rounded detector covariance. Very close to zero, amplitude cancellation
still approaches binary64 precision. A finite-frequency N channel is
not presumed to be exactly signal-free.

## Reproducible checks

- Standalone Rust normal-incidence analytic response and output budget.
- Independent Gauss-Legendre direct photon-path reference, unequal arms,
  collinear GW propagation, phase, translation, polarization invariance.
- Long-wavelength response and normalized overlap, PSD/Hermiticity,
  detector vs direct null basis, deterministic 1/4-worker output.
- 0-10 kHz bounded frequency grid, 24x48 and 48x96 sky nodes; compare path
  oracle and angular refinement using maximum absolute CSD error divided
  by maximum same-bin physical response. No division by a vanishing cross
  term or null power. Report direct null-to-active power ratio.

```bash
cargo test --manifest-path native/rust/Cargo.toml
python -m pip install -r requirements-test.txt -e ".[spectral]" ./native/python
ET_REQUIRE_RUST=1 OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/finite_arm_pilot.py
```

Native output+packed serialization budget is 2*16 bytes per complex
entry, with each frequency independently evaluated. Caller arrays,
Python validation/copies, sky metadata/tuple conversion and thread stacks
are not in this budget. Explicit node and worker limits apply; whole-process
RSS is reported separately. Native response has no automatic fallback to the
reference implementation.

The checks do not qualify an actual site, complete optical/readout response,
GPU or distributed execution, calibrated noise, or stochastic inference.

## Bounded measured evidence - 2026-12-29

[Repository checks 52542268625](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52542268625)
passed on PR head `9f74ffd6ac810c05d252da6489e2d62fd64380d1` (all
three jobs: Python/reference, independent C++ and native Rust).
The 10-frequency ideal-triangle fixture used 1,152 and 4,608 sky
directions. Max auto-scaled path-integral oracle discrepancy 5.634e-15;
max angular refinement discrepancy 1.879e-14. One/four-worker arrays
were bit-identical. Direct N amplitude was transformed before forming
the spectral power.

| Frequency (Hz) | N power / (D12 + D123 power) |
| ---: | ---: |
| 1 | 2.33557e-26 |
| 10 | 2.33557e-20 |
| 100 | 2.33574e-14 |
| 300 | 1.70374e-11 |
| 1000 | 2.35268e-8 |
| 3000 | 1.82054e-5 |
| 10000 | 6.11003e-2 |

At DC and 0.1 Hz the direct null powers are at or near the squared
binary64 cancellation floor; no relative precision claim at those
frequencies. One/four-worker coarse native calls (including Python
adapter) took 0.00827/0.00457 s; whole pilot 0.218 s, peak process RSS
55,960 KiB, output+serialization 2,880 bytes. These are bounded single
runs, not general scaling measurements. Geometry and both sky digests
are in the CI log. The result qualifies only the static ideal geometric
response, not current site coordinates or optical/readout calibration.

For the energy-density normalization in arXiv:2205.00416v3, use Eq. 11
and its S0 definition; the normalized overlap is distinct from R.

## Frozen independent sky coefficient contraction

`et_instrument.frozen_sky.FrozenSkyTransfer` caches only the dimensionless
directional response (frequency, sky node, channel, polarization) and computes
the explicit complex sum over supplied coefficients in Rust. Input order is
(frequency, sky node, plus/cross), already physically weighted by the source
model. No sky weighting, random draw, covariance factorization or FFT gain
is repeated in ET-Instrument. Direct null-basis amplitudes are evaluated
before projection. Cache budget: 96 bytes per frequency/node; projection
budget: input packed bytes plus two output buffers (96 bytes/frequency).
Caller arrays, Python packing/validation copies and thread stacks are
outside these numeric limits. Invalid inputs and budget violations fail
without a Python fallback.

The independent test uses explicit unequal arm lengths, arbitrary
complex plus and cross coefficients and a direct photon-path reference
sum; native preparation and projection are bit-identical across worker
counts. Ensemble and observation qualification is owned by ET-Cosmology.

Evidence: [CI 52573425599](https://github.com/guillaumeboileaupro/ET-Instrument/actions/runs/52573425599) passed on commit `c0cf2467fe3ba89e9f023dfc36cb7e2c48052a6a`. CI 52573425599 passed all three jobs. The Rust-response job passed the standalone cache/budget test and all 32 Python tests (C++ checks intentionally skipped in this job), including arbitrary complex coefficient/path-oracle agreement and bitwise preparation/projection worker parity. The integrated ensemble pilot belongs to ET-Cosmology.
