# SPDX-License-Identifier: GPL-3.0-only
"""Small independent ET strain-noise experiment; reads a local external curve.

The default checksum pins the published gwfast mirror of ET-0000A-18.
The 3000 frequency/combined-ASD pairs were cross-checked against kuibit's
ETD.dat. The original collaboration file was not independently retrieved.
No detector response scaling is inferred from this curve.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from et_instrument.design_curve import CurveQuantity, read_design_curve
from et_instrument.network_basis import triangle_basis_matrix
from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.periodogram import Observable, periodogram
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import GaussianSpectrumSampler

# Blob identity (not a commit) and the raw-file SHA-256 are separate.
SHA256 = "6060d0c500108841f25bc4d16feb47eaca791597e1d0dfb7752531dbe5f74736"


def run(path: Path) -> dict:
    curve = read_design_curve(path, frequency_column=0, value_column=1,
                              quantity=CurveQuantity.STRAIN_ASD,
                              configuration="ET-D historical combined LF/HF",
                              source="https://github.com/CosmoStatGW/gwfast/blob/master/psds/ET-0000A-18.txt",
                              expected_sha256=SHA256)
    axis = SampleAxis(256., 16384)
    f = np.fft.rfftfreq(axis.sample_count, 1/axis.sample_rate_hz)
    low, high = 3., 100.
    mask = (f >= low) & (f <= high)
    power = np.zeros(len(f))
    power[mask] = curve.evaluate(f[mask])
    theory = SpectralMatrix(FrequencyAxis(tuple(f)), ("ET1", "ET2", "ET3"),
                            Observable.STRAIN.value, power[:, None, None]*np.eye(3))
    sampler = GaussianSpectrumSampler(theory, axis)
    sums = np.zeros((len(f), 4))
    cross = np.zeros(len(f), complex)
    for seed in np.random.SeedSequence(2026).spawn(32):
        samples = sampler.draw_time_series(np.random.default_rng(seed))
        data = np.column_stack((samples, samples @ triangle_basis_matrix()[2]))
        p = periodogram(data, axis, ("ET1", "ET2", "ET3", "N"), Observable.STRAIN)
        empirical = np.diagonal(p.spectrum.values, axis1=1, axis2=2).real
        np.testing.assert_allclose(empirical.sum(axis=0)*p.frequency_resolution_hz,
                                   np.mean(data**2, axis=0), rtol=1e-12, atol=0)
        sums += empirical
        cross += p.spectrum.values[:, 0, 1]
    ratios = (sums[mask]/32)/power[mask, None]
    mean_ratios = ratios.mean(axis=0)
    cross_ratio = np.mean(cross[mask]/32/power[mask])
    np.testing.assert_allclose(mean_ratios, np.ones(4), atol=.02, rtol=0)
    if abs(cross_ratio) > .02:
        raise AssertionError("independent strain cross-power outside aggregate tolerance")
    return {"observable": "strain", "density_unit": "Hz^-1",
            "curve": curve.configuration, "source": curve.source, "source_sha256": curve.sha256,
            "original_archive_verified": False, "geometry": "three equal independent calibrated strain streams",
            "basis": ["ET1", "ET2", "ET3", "N=(ET1+ET2+ET3)/sqrt(3)"],
            "samples_per_channel": axis.sample_count, "duration_s": axis.duration_seconds,
            "sample_rate_hz": axis.sample_rate_hz, "df_hz": axis.sample_rate_hz/axis.sample_count,
            "band_hz": [low, high], "independent_realizations": 32,
            "bytes_per_strain_record": axis.sample_count*3*8,
            "mean_ensemble_periodogram_to_model": mean_ratios.tolist(),
            "normalized_mean_cross_power_ET1_ET2": [cross_ratio.real, cross_ratio.imag],
            "physical_qualification": "independent band-limited noise consistency only"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("curve", type=Path)
    print(json.dumps(run(parser.parse_args().curve), indent=2))
