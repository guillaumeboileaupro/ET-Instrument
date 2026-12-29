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
