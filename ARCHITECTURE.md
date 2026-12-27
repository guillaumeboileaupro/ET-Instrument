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

Python; optional native kernels. CPU execution is the reference path when applicable. Accelerator and distributed execution are tested independently when implemented. Lightweight fixtures support independent development and avoid unnecessary runtime coupling.

## Versioning

- Independent semantic-versioned releases.
- Version constraints and schema compatibility tests before adding runtime dependencies.
- Native bindings are optional until their platform builds and numerical checks pass.
- No circular dependency between implementation packages.
