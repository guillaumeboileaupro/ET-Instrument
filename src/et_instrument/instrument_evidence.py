# SPDX-License-Identifier: GPL-3.0-only
"""Deterministic ET response and noise fixture with machine-readable evidence.

    python -m et_instrument.instrument_evidence OUTPUT_DIRECTORY [--seed SEED] [--backend reference]

A synthetic numerical fixture for notebooks. The geometry is the ideal
historical 10 km triangle and all noise levels and couplings are assumed. It
is not a site, a current ET design or a calibrated sensitivity.
"""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from math import sqrt
from pathlib import Path
import platform

import numpy as np

from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.sky import gauss_legendre_sky
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import GaussianSpectrumSampler

from .environmental_noise import CHANNELS, DisplacementDriver, environmental_covariance
from .finite_arm import historical_triangle, isotropic_response, normalized_overlap
from .finite_arm_reference import isotropic_reference
from .geometry import triangle_tensors
from .network_basis import triangle_basis_matrix, triangle_basis_spectrum
from .noise import sum_independent_psd

SCHEMA = "et-instrument/instrument-evidence/1"
RESPONSE_HZ = (0., 1., 10., 30., 100., 300., 1000., 3000.)
SKY_NODES, FINE_SKY_NODES, PATH_NODES = (16, 32), (24, 48), 48
AXIS = SampleAxis(256., 1024)
BAND_HZ = (3., 100.)  # excludes DC and Nyquist
REALIZATIONS = 64
CHANNEL_POWER = (1., 1.5, .7)
# Two assumed environmental fields: couplings in strain/m and delays in s.
VELOCITY_ASD_10HZ = (1e-9, 6e-10)  # m/s/sqrt(Hz)
COUPLING_PER_M = ((5e-14, -4e-14, 3e-14), (3e-14, 5e-14, 6e-14))
COUPLING_DELAY_S = ((0., .004, .009), (.003, 0., -.005))
# Acceptance limits, chosen before evaluation: those of the finite-arm
# qualification pilot, and five standard errors for sampled statistics.
ORACLE, CONVERGENCE, ROUNDOFF, STANDARD_ERRORS = 1e-12, 1e-10, 1e-12, 5.


def _constituents(f):
    """Assumed strain PSD terms in Hz^-1, shape (term, frequency, channel)."""
    shape = np.stack(((5/f)**8, np.ones_like(f), (f/60)**2))*1e-48
    return shape[:, :, None]*np.array(CHANNEL_POWER)


def _couplings(f):
    """Complex strain/m transfer of each field, shape (frequency, channel, field)."""
    delay = np.array(COUPLING_DELAY_S).T
    return np.array(COUPLING_PER_M).T*np.exp(-2j*np.pi*f[:, None, None]*delay)


def _scaled(values, reference):
    scale = np.max(np.abs(reference), axis=(1, 2), keepdims=True)
    return float(np.max(np.abs(values-reference)/scale))


def _periodogram(samples):
    """One-sided X X^H per Hz; the modeled band excludes DC and Nyquist."""
    x = np.fft.rfft(samples, axis=0)
    return 2*x[:, :, None]*x[:, None, :].conj()/(AXIS.sample_rate_hz*AXIS.sample_count)


def _whitened_errors(mean, model, count):
    """Whitened mean periodogram minus identity, in standard errors."""
    scale = np.sqrt(np.einsum("fii->fi", model).real)
    norm = scale[:, :, None]*scale[:, None, :]
    lower = np.linalg.cholesky(model/norm)
    half = np.linalg.solve(lower, mean/norm)
    white = np.linalg.solve(lower, half.conj().swapaxes(1, 2)).mean(axis=0)
    return float(np.max(np.abs(white-np.eye(model.shape[1])))*sqrt(count*len(model)))


def _delay_errors(mean, model, modes, f, count):
    """Largest Gaussian score of the coupling delays, in standard errors.

    A frequency average can hide a phase error. The score weights each bin
    by its sensitivity to the delay of one channel in one field.
    """
    unit = model.real.max()
    inverse = np.linalg.inv(model/unit)
    residual = (mean-model)/unit
    scores = []
    for channel in range(modes.shape[1]):
        for field in range(modes.shape[2]):
            slope = np.zeros_like(model)
            slope[:, channel] = (-2j*np.pi*f*modes[:, channel, field])[:, None]*modes[:, :, field].conj()
            slope = (slope+slope.conj().swapaxes(1, 2))/unit
            weight = inverse @ slope
            score = count*np.einsum("fab,fbc,fca->", weight, inverse, residual).real
            scores.append(abs(score)/sqrt(count*np.einsum("fab,fba->", weight, weight).real))
    return float(max(scores))


def _version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"


def _response(backend):
    """Finite-arm response arrays, checks and null-channel measurements."""
    geometry = historical_triangle()
    f = np.array(RESPONSE_HZ)
    sky, fine = (gauss_legendre_sky(*n, frame_id=geometry.frame_id)
                 for n in (SKY_NODES, FINE_SKY_NODES))

    def evaluate(nodes, basis):
        if backend == "rust":
            return isotropic_response(geometry, f, nodes, basis=basis).values
        return isotropic_reference(geometry, f, nodes, basis=basis, n_path=PATH_NODES)

    detector, null = evaluate(sky, "detector"), evaluate(sky, "null")
    w = triangle_basis_matrix()
    tensors = np.array(triangle_tensors())
    static = .4*np.einsum("aij,bij->ab", tensors, tensors)
    checks = {
        "low_frequency_tensor_error": (_scaled(detector[:1], static[None]), ROUNDOFF),
        "null_basis_rotation_error": (_scaled(w @ detector @ w.T, null), ROUNDOFF),
        "static_null_response_relative": (
            float(abs(null[0, 2, 2])/null[0, 0, 0].real), ROUNDOFF),
        "angular_convergence_error": (_scaled(null, evaluate(fine, "null")), CONVERGENCE),
    }
    arrays = {"frequency_hz": f, "detector_response": detector, "null_basis_response": null}
    if backend == "rust":
        checks["native_path_oracle_error"] = (_scaled(
            null, isotropic_reference(geometry, f, sky, basis="null", n_path=PATH_NODES)), ORACLE)
        arrays["normalized_overlap"] = normalized_overlap(
            isotropic_response(geometry, f, sky), geometry)
    power = np.einsum("fii->fi", null).real
    measured = {"frequency_hz": list(RESPONSE_HZ),
                "null_to_active_response_power": (power[:, 2]/(power[:, 0]+power[:, 1])).tolist()}
    return arrays, checks, measured, {
        "design_id": geometry.design_id, "frame_id": geometry.frame_id,
        "geometry_sha256": geometry.identity(), "sky_sha256": sky.identity(),
        "sky_nodes": list(SKY_NODES), "fine_sky_nodes": list(FINE_SKY_NODES),
        "path_nodes": PATH_NODES}


def _noise(seed):
    """Constituent and environmental noise arrays, checks and realizations."""
    grid = np.fft.rfftfreq(AXIS.sample_count, 1/AXIS.sample_rate_hz)
    inside = (grid >= BAND_HZ[0]) & (grid <= BAND_HZ[1])
    f = grid[inside]
    axis = FrequencyAxis(tuple(f.tolist()))
    terms = _constituents(f)
    independent = np.array([[sum_independent_psd(terms[:, k, i].tolist()) for i in range(3)]
                            for k in range(len(f))])
    couplings = _couplings(f)
    drivers = tuple(DisplacementDriver.from_velocity_asd(
        f"assumed-field-{m}", axis, VELOCITY_ASD_10HZ[m]*10/f, couplings[:, :, m])
        for m in range(2))
    total = environmental_covariance(axis, independent, drivers)
    null = triangle_basis_spectrum(total)

    # Independent elementwise expression, without the covariance builder.
    displacement = np.array(VELOCITY_ASD_10HZ)*10/f[:, None]/(2*np.pi*f[:, None])
    expected = np.zeros_like(total.values)
    for m in range(2):
        for i in range(3):
            for j in range(3):
                phase = 2*np.pi*f*(COUPLING_DELAY_S[m][j]-COUPLING_DELAY_S[m][i])
                expected[:, i, j] += (displacement[:, m]**2*COUPLING_PER_M[m][i]
                                      * COUPLING_PER_M[m][j]*np.exp(1j*phase))
    expected[:, range(3), range(3)] += terms.sum(axis=0)

    # Measured records: independent strain and displacement fields are drawn
    # separately, coupled, and added; the total covariance is not used.
    full = FrequencyAxis(tuple(grid.tolist()))

    def sampler(channels, unit, psd):
        values = np.zeros((len(grid), len(channels), len(channels)))
        values[inside] = psd[:, :, None]*np.eye(len(channels))
        return GaussianSpectrumSampler(SpectralMatrix(full, channels, unit, values), AXIS)

    strain = sampler(CHANNELS, "strain", independent)
    ground = sampler(("field0", "field1"), "metre", displacement**2)
    applied = np.zeros((len(grid), 3, 2), complex)
    applied[inside] = couplings
    w = triangle_basis_matrix()
    mean, null_mean, first = 0., 0., None
    for stream in np.random.SeedSequence(seed).spawn(REALIZATIONS):
        a, b = (np.random.Generator(np.random.PCG64(s)) for s in stream.spawn(2))
        instrument, field = strain.draw_time_series(a), ground.draw_time_series(b)
        environment = np.fft.irfft(np.einsum(
            "fim,fm->fi", applied, np.fft.rfft(field, axis=0)), n=len(field), axis=0)
        x = instrument+environment
        mean = mean+_periodogram(x)[inside]/REALIZATIONS
        null_mean = null_mean+_periodogram(x @ w.T)[inside, 2, 2].real/REALIZATIONS
        if first is None:
            first = {"strain_samples": x, "instrument_samples": instrument,
                     "environment_samples": environment, "displacement_samples": field}
    modes = couplings*displacement[:, None, :]
    null_ratio = null_mean/null.values[:, 2, 2].real
    checks = {
        "noise_covariance_oracle_error": (_scaled(total.values, expected), ROUNDOFF),
        "measured_noise_max_standard_errors": (
            _whitened_errors(mean, total.values, REALIZATIONS), STANDARD_ERRORS),
        "measured_coupling_delay_max_standard_errors": (
            _delay_errors(mean, total.values, modes, f, REALIZATIONS), STANDARD_ERRORS),
        "measured_null_noise_standard_errors": (
            float(abs(null_ratio.mean()-1)*sqrt(REALIZATIONS*len(f))), STANDARD_ERRORS),
    }
    arrays = {"frequency_hz": f, "constituent_strain_psd": terms,
              "independent_strain_psd": independent, "displacement_psd": displacement**2,
              "strain_per_m": couplings, "strain_csd": total.values, "null_basis_csd": null.values}
    return arrays, first, checks


def build(seed: int, backend: str = "rust"):
    """Return (arrays by file name, evidence dictionary)."""
    if type(seed) is not int or not 0 <= seed < 2**53:
        raise ValueError("nonnegative integer seed below 2^53 required")
    if backend not in ("rust", "reference"):
        raise ValueError("backend must be rust or reference")
    response, response_checks, measured, identity = _response(backend)
    noise, samples, noise_checks = _noise(seed)
    config = {"seed": seed, "rng": "PCG64/SeedSequence.spawn", "realizations": REALIZATIONS,
              "backend": backend, "response": identity, "channels": list(CHANNELS),
              "null_basis_channels": ["D12", "D123", "N"],
              "sample_rate_hz": AXIS.sample_rate_hz, "sample_count": AXIS.sample_count,
              "band_hz": list(BAND_HZ), "channel_power": list(CHANNEL_POWER),
              "velocity_asd_10hz_m_s_rthz": list(VELOCITY_ASD_10HZ),
              "coupling_strain_per_m": [list(x) for x in COUPLING_PER_M],
              "coupling_delay_s": [list(x) for x in COUPLING_DELAY_S]}
    evidence = {
        "schema": SCHEMA, "qualification": "numerical fixture", "configuration": config,
        "configuration_sha256": hashlib.sha256(
            json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": {**{name: _version(name) for name in
                           ("et-instrument", "et-instrument-rust-native", "gw-core", "gw-constants")},
                        "numpy": np.__version__, "python": platform.python_version(),
                        "machine": platform.machine()},
        "checks": {name: {"value": value, "limit": limit, "passed": bool(value <= limit)}
                   for name, (value, limit) in {**response_checks, **noise_checks}.items()},
        "measurements": measured,
    }
    evidence["passed"] = all(c["passed"] for c in evidence["checks"].values())
    return {"response.npz": response, "noise.npz": noise, "samples.npz": samples}, evidence


def write(directory: Path, seed: int, backend: str = "rust") -> dict:
    """Write into a new directory; an existing one is never modified."""
    arrays, evidence = build(seed, backend)
    directory = Path(directory)
    directory.mkdir(parents=True)
    evidence["files_sha256"] = {}
    for name, items in arrays.items():
        np.savez(directory/name, **items)
        evidence["files_sha256"][name] = hashlib.sha256((directory/name).read_bytes()).hexdigest()
    (directory/"evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False)+"\n", encoding="ascii")
    return evidence


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Write a synthetic ET response and noise fixture.")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=20270101)
    parser.add_argument("--backend", choices=("rust", "reference"), default="rust")
    args = parser.parse_args(argv)
    evidence = write(args.directory, args.seed, args.backend)
    print(json.dumps(evidence, indent=2, sort_keys=True))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
