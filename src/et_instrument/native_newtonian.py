# SPDX-License-Identifier: GPL-3.0-only
"""Explicit C++ reference-model backend; no fallback to NumPy."""
import numpy as np
from gw_constants import ET_TRIANGLE_2020_ARM_M
from .newtonian_reference import _inputs


def body_wave_strain_csd_native(frequency_hz, velocity_csd, *, density_kg_m3=2800.,
                                p_fraction=1/3, arm_length_m=ET_TRIANGLE_2020_ARM_M):
    f, c = _inputs(frequency_hz, velocity_csd)
    from et_instrument_native import body_wave
    return np.asarray(body_wave(f.tolist(), c.tolist(), density_kg_m3, p_fraction, arm_length_m))


def rayleigh_strain_csd_native(frequency_hz, vertical_velocity_csd, *, depth_m,
                               density_kg_m3=2800., arm_length_m=ET_TRIANGLE_2020_ARM_M,
                               gamma=.87):
    f, c = _inputs(frequency_hz, vertical_velocity_csd)
    from et_instrument_native import rayleigh
    return np.asarray(rayleigh(f.tolist(), c.tolist(), depth_m, density_kg_m3, arm_length_m, gamma))


def isotropic_triangle_sgwb_csd_native(frequency_hz, omega_gw, *, hubble_s_inv):
    omega = np.asarray(omega_gw)
    if np.iscomplexobj(omega):
        raise ValueError("expected real Omega_GW")
    f, _ = _inputs(frequency_hz, omega)
    from et_instrument_native import isotropic_triangle
    return np.asarray(isotropic_triangle(f.tolist(), omega.tolist(), hubble_s_inv)).reshape(-1,3,3)
