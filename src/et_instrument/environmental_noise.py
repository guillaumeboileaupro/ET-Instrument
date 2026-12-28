# SPDX-License-Identifier: GPL-3.0-only
"""Frequency-dependent shared environmental drivers in calibrated ET strain."""

from dataclasses import dataclass

import numpy as np

from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix
from gw_core.stochastic import covariance_from_modes

from .noise import velocity_asd_to_displacement_psd

CHANNELS = ("ET1", "ET2", "ET3")


@dataclass(frozen=True, eq=False)
class DisplacementDriver:
    """One independent environmental displacement field and complex couplings.

    displacement_psd: (frequency,) in m^2/Hz.
    strain_per_m: (frequency,3) complex calibrated strain/metre transfer,
    ordered ET1/ET2/ET3. A transfer function is supplied by the caller,
    not predicted or inferred from a site, seismic field or Newtonian model.
    """
    name: str
    frequencies: FrequencyAxis
    displacement_psd: np.ndarray
    strain_per_m: np.ndarray

    def __post_init__(self):
        if not isinstance(self.name,str) or not self.name.strip():
            raise ValueError("driver name must be nonempty")
        if not isinstance(self.frequencies,FrequencyAxis) or np.iscomplexobj(self.displacement_psd):
            raise ValueError("expected matched frequency axis and real PSD")
        p = np.array(self.displacement_psd,dtype=float,copy=True)
        transfer = np.array(self.strain_per_m,dtype=complex,copy=True)
        n = len(self.frequencies.frequencies_hz)
        if (p.shape != (n,) or transfer.shape != (n,3)
                or np.any(p<0) or not np.isfinite(p).all()
                or not np.isfinite(transfer).all()):
            raise ValueError("invalid displacement PSD or strain coupling")
        p.setflags(write=False)
        transfer.setflags(write=False)
        object.__setattr__(self,"displacement_psd",p)
        object.__setattr__(self,"strain_per_m",transfer)

    @classmethod
    def from_velocity_asd(cls,name: str,frequencies: FrequencyAxis,
                          velocity_asd: np.ndarray,strain_per_m: np.ndarray):
        """Convert supplied m/s/sqrt(Hz) velocity ASD to displacement PSD.

        All frequencies must be positive; a DC displacement value requires
        an explicitly supplied PSD through the primary constructor.
        """
        if np.iscomplexobj(velocity_asd):
            raise ValueError("velocity ASD must be real")
        v = np.asarray(velocity_asd,dtype=float)
        if v.shape != (len(frequencies.frequencies_hz),):
            raise ValueError("velocity ASD must match the frequency grid")
        p = np.array([velocity_asd_to_displacement_psd(float(f),float(x))
                      for f,x in zip(frequencies.frequencies_hz,v,strict=True)])
        return cls(name,frequencies,p,strain_per_m)


def environmental_covariance(frequencies: FrequencyAxis, independent_strain_psd: np.ndarray,
                             drivers: tuple[DisplacementDriver, ...]) -> SpectralMatrix:
    """Compose independent instrumental and environmental strain noise modes.

    Each driver is a separate statistically independent field. The model
    preserves the signed complex coupling and permits unequal channel
    auto powers and frequency-dependent cross phase. This is instrument
    noise covariance, not the gravitational-wave overlap reduction
    function or a forecast of stochastic sensitivity.
    """
    if any(not isinstance(d,DisplacementDriver) for d in drivers):
        raise ValueError("expected displacement drivers")
    if len({d.name for d in drivers}) != len(drivers):
        raise ValueError("duplicate driver names")
    if any(d.frequencies != frequencies for d in drivers):
        raise ValueError("driver frequency grid must match; no implicit interpolation")
    n = len(frequencies.frequencies_hz)
    b = np.empty((n,3,len(drivers)),dtype=complex)
    for i,driver in enumerate(drivers):
        with np.errstate(over="ignore",invalid="ignore"):
            b[:,:,i] = np.sqrt(driver.displacement_psd)[:,None]*driver.strain_per_m
    return covariance_from_modes(frequencies,CHANNELS,"strain",independent_strain_psd,b)
