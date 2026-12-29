# SPDX-License-Identifier: GPL-3.0-only
"""Newtonian-noise reference operators, Janssens et al., arXiv:2206.06809v2.

One-sided calibrated complex CSDs; not a full site-specific ET covariance.
"""
import numpy as np

from gw_constants import G_M3_KG_S2 as G, ET_TRIANGLE_2020_ARM_M


def _inputs(frequency_hz, velocity_csd):
    f, c = np.asarray(frequency_hz), np.asarray(velocity_csd, dtype=complex)
    if (np.iscomplexobj(f) or f.ndim != 1 or f.size == 0 or c.shape != f.shape
            or not np.isfinite(f).all() or np.any(f <= 0)
            or np.any(np.diff(f) <= 0) or not np.isfinite(c).all()):
        raise ValueError("expected a positive increasing frequency grid and finite velocity CSD")
    return f, c


def body_wave_strain_csd(frequency_hz, velocity_csd, *, density_kg_m3=2800.,
                         p_fraction=1/3, arm_length_m=ET_TRIANGLE_2020_ARM_M):
    """Eq. 6, single test-mass coupling. Velocity CSD in (m/s)^2/Hz.

    Preserve signed complex CSD; converting velocity to displacement adds
    (2*pi*f)^-2. The paper's factor five is a conservative magnitude
    estimate over coupling locations, not a coherent detector matrix.
    """
    f, c = _inputs(frequency_hz, velocity_csd)
    if (not all(np.isfinite(v) and v > 0 for v in (density_kg_m3, arm_length_m))
            or not np.isfinite(p_fraction) or not 0 <= p_fraction <= 1):
        raise ValueError("invalid physical parameters")
    result = c * (4*np.pi*G*density_kg_m3/3)**2 * (3*p_fraction+1) / (
        arm_length_m**2 * (2*np.pi*f)**6)
    if not np.isfinite(result).all():
        raise ValueError("strain CSD outside numerical range")
    return result


def isotropic_triangle_sgwb_csd(frequency_hz, omega_gw, *, hubble_s_inv):
    """One-sided strain CSD for the co-located long-wavelength 60-degree ET.

    Eq. 8: S0=9 H0^2/(40 pi^2 f^3). Normalized ORF has diagonal 1,
    off-diagonal -1/2 for cyclic detector signs. Not finite-arm/site ORF.
    """
    f = np.asarray(frequency_hz)
    omega = np.asarray(omega_gw)
    if (np.iscomplexobj(omega) or omega.shape != f.shape
            or not np.isfinite(omega).all() or np.any(omega < 0)
            or not np.isfinite(hubble_s_inv) or hubble_s_inv <= 0):
        raise ValueError("invalid Omega_GW or Hubble rate")
    f, _ = _inputs(f, omega)
    gamma = 1.5*np.eye(3) - 0.5
    scale = 9*hubble_s_inv**2 * omega / (40*np.pi**2*f**3)
    result = scale[:, None, None]*gamma
    if not np.isfinite(result).all():
        raise ValueError("strain CSD outside numerical range")
    return result


def rayleigh_strain_csd(frequency_hz, vertical_velocity_csd, *, depth_m,
                        density_kg_m3=2800., arm_length_m=ET_TRIANGLE_2020_ARM_M, gamma=0.87):
    """Eqs. 1-5, single mass, published Terziet half-space velocity model.

    Vertical velocity CSD in (m/s)^2/Hz; published v_R fit is 1-100 Hz.
    No spatial extrapolation or automatic detector correlation matrix.
    """
    f, c = _inputs(frequency_hz, vertical_velocity_csd)
    if (np.any(f < 1) or np.any(f > 100)
            or not np.isfinite(depth_m) or depth_m < 0
            or not all(np.isfinite(v) and v > 0 for v in (density_kg_m3, arm_length_m, gamma))):
        raise ValueError("outside the reference model domain")
    vr = 2000*np.exp(-f/4) + 300
    k = 2*np.pi*f/vr
    qp = k*np.sqrt(1-(vr/4050)**2)
    qs = k*np.sqrt(1-(vr/2400)**2)
    zeta = np.sqrt(qp/qs)
    r = ((-k*(1+zeta)*np.exp(-k*depth_m)
          + (2/3)*(2*k*np.exp(-qp*depth_m) + zeta*qs*np.exp(-qs*depth_m)))
         / (k*(1-zeta)))**2
    result = c * (np.sqrt(2)*np.pi*G*gamma*density_kg_m3)**2 * r / (
        arm_length_m**2 * (2*np.pi*f)**6)
    if not np.isfinite(result).all():
        raise ValueError("strain CSD outside numerical range")
    return result
