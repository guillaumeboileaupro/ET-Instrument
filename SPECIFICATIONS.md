# ET-Instrument - Requirements

## Purpose

Einstein Telescope instrument response, noise and sensitivity models.

## Deliverables

Instrument configurations, channel responses, noise spectra, covariance models and sensitivity diagnostics.

## Functional requirements

### ETI-01 - Define detector and channel conventions

Specify configurations, channel labels, coordinate frames, sampling and spectral units.

### ETI-02 - Model instrumental noise and correlations

Implement and validate documented constituent noise and cross-spectral models, including covariance consistency.

### ETI-03 - Develop detector response and network observables

Define response functions and channel combinations with documented assumptions.

### ETI-04 - Qualify noise budgets and sensitivity

Compare reference spectra, covariance properties, channel responses and sensitivity diagnostics.

### ETI-05 - Deliver configurable simulation interfaces

Provide reproducible input/output fixtures, CLI and notebooks for signal and noise scenarios.

## Quality requirements

- Inputs, units, conventions and supported parameter domains are documented.
- Invalid inputs fail explicitly rather than producing ambiguous results.
- Public interfaces, configuration schemas and release compatibility are tested.
- Numerical claims require reproducible reference calculations and documented tolerances.
- Performance evidence includes elapsed time, memory use, data size and numerical agreement.
- Linux releases include installation and direct-use examples.

## Operational acceptance

The [implementation sequence](DEV_PLAN.md#implementation-sequence-and-acceptance) defines concrete, independently testable checkpoints for the functional requirements. The [backlog](TODO.md#implementation-checkpoints) tracks the corresponding implementation status.
