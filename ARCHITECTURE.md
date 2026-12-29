# ET-Instrument - Architecture

## Responsibilities

Einstein Telescope instrument response, noise and sensitivity models.

Instrument configurations, channel responses, noise spectra, covariance models and sensitivity diagnostics.

## Component boundary

Own ET detector geometry, response, channel combinations, instrument noise, seismic/Newtonian coupling and sensitivity curves. Keep inference algorithms outside the instrument library.

The scientific or technical implementation owns its domain contracts and exposes tested interfaces. Data formats may vary by workload but shared schema versions, units, axes and provenance remain explicit. Native implementations use stable data interfaces and are independently validated. Release dependencies are versioned only when compatible artifacts exist; the initial integration contracts do not imply that dependencies have already been released.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |

```mermaid
flowchart TD
  USER[User workflow] --> API[Public or local interface]
  API --> IMPL[ET-Instrument implementation]
  IMPL --> OUT[ET-Instrument results and diagnostics]
  IMPL --> DEP0[GW-Core]

```

## Execution

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated response and complex environmental/noise covariance to Rust, with independent C++ scientific/GPU kernels when needed. Preserve explicit site, geometry and reference-design metadata; no nominal-design substitutions.

## Versioning

- Independent semantic-versioned releases.
- Version constraints and schema compatibility tests before adding runtime dependencies.
- Native bindings are optional until their platform builds and numerical checks pass.
- No circular dependency between implementation packages.


## Shared physical constants

Consume [GW-Constants](https://github.com/guillaumeboileaupro/GW-Constants) at a pinned compatible catalog version when physical or detector reference values are needed. Do not introduce local duplicates. Keep explicit model parameters, actual orbits, and historical reproduction fixtures distinct from the universal catalog.

## Finite-arm response ownership

The Rust `et-instrument-kernels` library owns the static finite-light-time
bare-Michelson directional response and frequency-parallel isotropic reduction.
PyO3 exposes packed complex128 output without silently selecting the independent
Python photon-path oracle. GW-Constants supplies c and the separate historical
triangle parameter; GW-Core supplies the frame-labelled angular quadrature.
Geometry carries explicit coordinates, frame and design identity. Physical
response and normalized overlap are separate quantities; the null basis is
formed on amplitudes before covariance. ET-Cosmology consumes dimensionless
response, not optical transfer or a sensitivity curve. C++20 retains the
independent environmental coupling/covariance models.
