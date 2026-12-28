# Dependency contracts

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Spectral integration (optional extra) |

Each integration records the compatible release and shared schema version in its manifest. Package dependency constraints are added only after the referenced artifacts and their interfaces are available. Optional GPU, scheduler, model and framework adapters do not prevent basic independent installation.

The `spectral` extra consumes GW-Core schema 1. The tested development
revision and numerical backend are pinned in `requirements-test.txt`.

The covariance integration uses the GW-Core stochastic API for independent latent driver modes and complex coherence; the corresponding commit is pinned in the test requirements.
