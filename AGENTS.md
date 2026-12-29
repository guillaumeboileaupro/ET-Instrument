# ET-Instrument - Development guide

## Scope

Einstein Telescope instrument response, noise and sensitivity models.

## Ownership and interface boundaries

Own ET detector geometry, response, channel combinations, instrument noise, seismic/Newtonian coupling and sensitivity curves. Keep inference algorithms outside the instrument library.

## Working on this repository

- Keep domain responsibilities and interface contracts explicit.
- Maintain documented units, parameter conventions, error handling and validation fixtures.
- Add tests for changed behavior and boundary conditions.
- For numerical changes, record reference comparisons and tolerances.
- For optimization changes, compare elapsed time, peak memory and numerical agreement.
- Keep dependency releases and contracts compatible with their documented versions.

## Development sequence

1. Select a task and checkpoint in [TODO.md](TODO.md); read its acceptance criteria in [DEV_PLAN.md](DEV_PLAN.md).
2. Define input/output contracts, units, supported domain, failure states and the smallest independent fixture before implementing behavior.
3. Keep optional backends independently installable. Compare scientifically meaningful outputs using an independently justified tolerance; record runtime and peak memory for performance changes.
4. Extend tests for normal, boundary and invalid cases. Distinguish contract fixtures from physical reference results. Update the matching task only when evidence exists.

## Domain priorities

- ETI-01.1: Define ET configurations explicitly.
- ETI-02.1: Implement HF/LF constituent noise budgets.
- ETI-02.2: Develop seismic and Newtonian noise models.
- ETI-03.1: Develop network and null response.
- ETI-04.1: Qualify spectral comparisons and sensitivity.
- ETI-04.2: Separate correlation observables from sensitivity forecasts.

## Checks

```bash
python3 scripts/check_specification.py
python3 -m pip install -r requirements-test.txt -e ".[spectral]"
python3 -m unittest discover -s tests -v
```

See [requirements](SPECIFICATIONS.md), [architecture](ARCHITECTURE.md) and [validation](docs/VALIDATION.md).

## Native production and shared constants (architecture decision 2026-12-27)

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated response and complex environmental/noise covariance to Rust, with independent C++ scientific/GPU kernels when needed. Preserve explicit site, geometry and reference-design metadata; no nominal-design substitutions.

Use a pinned GW-Constants catalog for production physical literals; do not replace independent reference tests, versioned historical inputs or adjustable model parameters. New numerical production work must include a native path and independent equivalence, resource and deployment checks. Existing Python implementations remain references until corresponding native gates pass.
