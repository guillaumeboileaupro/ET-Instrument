# SPDX-License-Identifier: GPL-3.0-only
"""Conditional Newtonian covariance from externally supplied witness modes.

The modes are already calibrated velocity factors (m/s)/sqrt(Hz), not
measured scalar ASD assumed coherent. All witnesses share the single-mass
reference scalar response. Projection supplies signed complex geometry,
orientation, phase and relative calibration. The two populations may be
summed only if their independent latent drivers are disjoint.
"""
import numpy as np
from gw_constants import ET_TRIANGLE_2020_ARM_M
from gw_core.contracts import FrequencyAxis
from gw_core.spectral_matrix import SpectralMatrix

from .newtonian_reference import body_wave_strain_csd, rayleigh_strain_csd
from .environmental_noise import CHANNELS


def newtonian_network(frequencies, velocity_modes, projection, *,
                      model, backend, density_kg_m3, arm_length_m=ET_TRIANGLE_2020_ARM_M,
                      p_fraction=None, depth_m=None, gamma=None):
    """Return one-sided strain CSD in ordered ET1/ET2/ET3.

    velocity_modes[f,w,q] parameterize S_v = B B^H; projection[f,i,w]
    parameterizes the caller's dimensionless signed transfer W. The
    single-mass power response T(f) gives S_h = T W B B^H W^H.
    Native and reference algorithms independently contract the modes.
    No site geometry is inferred; no differing depth or medium per
    witness, cross-population covariance or calibrated site claim.
    """
    if not isinstance(frequencies,FrequencyAxis):
        raise ValueError("explicit frequency axis required")
    f=np.asarray(frequencies.frequencies_hz)
    b=np.asarray(velocity_modes,dtype=complex)
    m=np.asarray(projection,dtype=complex)
    if (b.ndim!=3 or b.shape[0]!=len(f) or not b.shape[1] or not b.shape[2]
            or m.shape!=(len(f),3,b.shape[1]) or not np.isfinite(b).all()
            or not np.isfinite(m).all()):
        raise ValueError("invalid frequency, witness, mode or detector projection axes")
    if model=="body":
        if p_fraction is None or depth_m is not None or gamma is not None:
            raise ValueError("body model requires P fraction only")
        args=(density_kg_m3,p_fraction,arm_length_m)
        if backend=="cpp":
            from et_instrument_native import body_wave_network
            out=body_wave_network(f.tolist(),b.tolist(),m.tolist(),*args)
        elif backend=="reference":
            power=body_wave_strain_csd(f,np.ones(len(f)),density_kg_m3=density_kg_m3,
                                       p_fraction=p_fraction,arm_length_m=arm_length_m).real
    elif model=="rayleigh":
        if depth_m is None or gamma is None or p_fraction is not None:
            raise ValueError("Rayleigh model requires common depth and gamma")
        args=(depth_m,density_kg_m3,arm_length_m,gamma)
        if backend=="cpp":
            from et_instrument_native import rayleigh_network
            out=rayleigh_network(f.tolist(),b.tolist(),m.tolist(),*args)
        elif backend=="reference":
            power=rayleigh_strain_csd(f,np.ones(len(f)),depth_m=depth_m,
                                      density_kg_m3=density_kg_m3,arm_length_m=arm_length_m,
                                      gamma=gamma).real
    else:
        raise ValueError("unknown Newtonian model")
    if backend=="reference":
        modes=m @ (np.sqrt(power)[:,None,None]*b)
        out=modes @ modes.conj().swapaxes(1,2)
    elif backend=="cpp":
        out=np.asarray(out,dtype=complex).reshape(len(f),3,3)
    else:
        raise ValueError("explicit cpp or reference backend required")
    return SpectralMatrix(frequencies,CHANNELS,"strain",out)
