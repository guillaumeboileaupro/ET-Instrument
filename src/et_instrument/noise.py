# SPDX-License-Identifier: GPL-3.0-only
"""Scalar one-sided noise spectra at a single frequency.

All combinations require matching units; correlated channels require their
full covariance rather than either independent-noise operation below.
"""
from math import fsum, isfinite, pi
from typing import Iterable


def sum_independent_psd(contributions: Iterable[float]) -> float:
    """Add PSDs of mutually uncorrelated contributions of the same units."""
    values = tuple(contributions)
    if not values or any(not isfinite(x) or x < 0 for x in values):
        raise ValueError("expected nonnegative finite PSD contributions")
    return fsum(values)


def combine_independent_psd(channels: Iterable[float]) -> float:
    """PSD of an inverse-variance weighted common signal estimate.

    Channel responses must be identical after calibration; noise must be
    uncorrelated. Strictly positive PSDs avoid undefined inverse weights.
    Scaling avoids overflow when taking the reciprocal of very small PSDs.
    """
    values = tuple(channels)
    if not values or any(not isfinite(x) or x <= 0 for x in values):
        raise ValueError("expected positive finite channel PSDs")
    scale = min(values)
    result = scale / fsum(scale / value for value in values)
    if result == 0:
        raise ValueError("combined PSD underflows")
    return result


def velocity_asd_to_displacement_psd(frequency_hz: float, velocity_asd: float) -> float:
    """Convert m/s/sqrt(Hz) to m^2/Hz for a positive Fourier frequency."""
    if not isfinite(frequency_hz) or frequency_hz <= 0:
        raise ValueError("frequency must be positive and finite")
    if not isfinite(velocity_asd) or velocity_asd < 0:
        raise ValueError("velocity ASD must be nonnegative and finite")
    amplitude = (velocity_asd / frequency_hz) / (2*pi)
    result = amplitude * amplitude
    if not isfinite(result) or (velocity_asd > 0 and result == 0):
        raise ValueError("displacement PSD outside floating-point range")
    return result
