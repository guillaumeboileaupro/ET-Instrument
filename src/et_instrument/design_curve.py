# SPDX-License-Identifier: GPL-3.0-only
"""Explicit external strain design curves, not environmental witness data."""
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
import hashlib

import numpy as np


class CurveQuantity(str, Enum):
    STRAIN_PSD = "strain_psd_Hz^-1"
    STRAIN_ASD = "strain_asd_Hz^-1/2"


@dataclass(frozen=True)
class DesignCurve:
    configuration: str
    source: str
    sha256: str
    frequency_hz: np.ndarray
    strain_psd: np.ndarray

    def evaluate(self, frequency_hz: np.ndarray) -> np.ndarray:
        """Log-linear interpolation of positive PSD; no extrapolation."""
        f = np.asarray(frequency_hz, dtype=float)
        if not np.all(np.isfinite(f) & (f >= self.frequency_hz[0])
                      & (f <= self.frequency_hz[-1])):
            raise ValueError("frequency outside source curve domain")
        return np.exp(np.interp(np.log(f), np.log(self.frequency_hz),
                                np.log(self.strain_psd)))


def read_design_curve(path: Path, *, frequency_column: int, value_column: int,
                      quantity: CurveQuantity, configuration: str, source: str,
                      expected_sha256: str) -> DesignCurve:
    """Read an identified whitespace-delimited external curve (zero-based columns).

    Source documentation must establish the strain calibration, detector
    geometry and ASD/PSD convention. No geometry scaling or conversion
    from another physical observable is implicit.
    """
    if not isinstance(quantity, CurveQuantity):
        raise ValueError("explicit strain ASD or PSD convention required")
    if not configuration.strip() or not source.strip():
        raise ValueError("source and configuration are required")
    if (type(frequency_column) is not int or type(value_column) is not int
            or min(frequency_column, value_column) < 0
            or frequency_column == value_column):
        raise ValueError("distinct nonnegative column indices required")
    raw = Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected_sha256:
        raise ValueError("source curve checksum mismatch")
    from io import BytesIO
    data = np.loadtxt(BytesIO(raw), usecols=(frequency_column, value_column), ndmin=2)
    f, p = data.T
    if len(f) < 2 or not np.all(np.isfinite(data) & (data > 0)) or not np.all(np.diff(f) > 0):
        raise ValueError("positive finite curve with strictly increasing frequencies required")
    if quantity is CurveQuantity.STRAIN_ASD:
        with np.errstate(over="ignore", under="ignore"):
            p = p**2
    if not np.all(np.isfinite(p) & (p > 0)):
        raise ValueError("PSD outside floating-point range")
    f = f.copy()
    p = p.copy()
    f.setflags(write=False)
    p.setflags(write=False)
    return DesignCurve(configuration, source, digest, f, p)
