# ET-Instrument

Einstein Telescope instrument response, noise and sensitivity models.

## Scope

Instrument configurations, channel responses, noise spectra, covariance models and sensitivity diagnostics.

## Development status

A Python reference implements co-located long-wavelength triangle tensors, strain contraction, independent PSD sums and calibrated-channel combinations, and velocity ASD conversion.

## Technology

Python; optional native kernels. Linux is the target platform. Software releases are distributed through GitHub Releases and applicable Python and Conda package channels.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |

## Development

```bash
python3 scripts/check_specification.py
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
