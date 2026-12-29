# ET-Instrument

Einstein Telescope instrument response, noise and sensitivity models.

## Scope

Instrument configurations, channel responses, noise spectra, covariance models and sensitivity diagnostics.

## Development status

A Python reference implements co-located long-wavelength triangle tensors, strain contraction, independent PSD sums and calibrated-channel combinations, and velocity ASD conversion.

## Technology

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Port calibrated response and complex environmental/noise covariance to Rust, with independent C++ scientific/GPU kernels when needed. Preserve explicit site, geometry and reference-design metadata; no nominal-design substitutions.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Spectral integration (optional extra) |

## Development

```bash
python3 scripts/check_specification.py
python3 -m pip install -r requirements-test.txt -e ".[spectral]"
python3 -m unittest discover -s tests -v
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).

### Triangular network covariance

`et_instrument.network_basis` provides the orthonormal D12, D123, N
basis for ordered cyclic ET1, ET2, ET3 channels. Transform detector
tensors or GW-Core complex `SpectralMatrix` objects using
`triangle_basis_tensors` and `triangle_basis_spectrum`.
The N channel cancels the co-located long-wavelength tensor signal,
not unequal or correlated instrumental noise.

### Environmental noise covariance

The optional `et_instrument.environmental_noise` module combines independent calibrated strain PSDs with independent displacement drivers, each with a supplied complex strain-per-metre transfer on the same frequency grid. Use `DisplacementDriver.from_velocity_asd` for positive-frequency velocity ASD inputs. The result is a GW-Core complex spectral matrix in strain units, compatible with the triangular network basis and common coherence diagnostics. Coupling functions must be supplied, not inferred from a site. Instrumental noise covariance is distinct from a gravitational-wave overlap reduction function and does not establish stochastic sensitivity.

### C++20 reference kernels

Build standalone with CMake, GCC/Clang, and an exact checkout of GW-Constants at `9fe32be3d39e883388903c8738179a75d7972c1c`:

```bash
cmake -S native/cpp -B build/native -DCMAKE_BUILD_TYPE=Release -DGW_CONSTANTS_ROOT=/path/to/GW-Constants
cmake --build build/native
ctest --test-dir build/native --output-on-failure
```

For the explicit Python adapter, install `pybind11==2.13.6`, configure additionally with `-DET_BUILD_PYTHON=ON -Dpybind11_DIR="$(python -m pybind11 --cmakedir)"`, then add `build/native` to `PYTHONPATH`. Import `et_instrument.native_newtonian`; no automatic Python fallback. See [qualification](docs/VALIDATION.md).
