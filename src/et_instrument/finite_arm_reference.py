# SPDX-License-Identifier: GPL-3.0-only
"""Independent path integral reference (not an automatic production fallback)."""
import numpy as np

from gw_constants import C_M_S
from .finite_arm import _frame, _basis, _frequency, StaticNetworkGeometry, DEFAULT_OUTPUT_BYTES
from .network_basis import triangle_basis_matrix


def _path_integral(geometry, f, k, u, v, n_path):
    """Integrate phases directly at the two photon segment spacetime samples.

    k,u,v are (sky,3). Return (sky,channel,polarization) at one frequency.
    No analytic sinc or midpoint phase is shared with the Rust implementation.
    """
    x,w = np.polynomial.legendre.leggauss(n_path)
    x,w = (x+1)/2,w/2
    result = np.zeros((len(k),3,2),dtype=complex)
    for i, (start, pos, neg) in enumerate(geometry.positions_m):
        for endpoint, sign in ((pos,1.),(neg,-1.)):
            delta = endpoint-start
            length = np.linalg.norm(delta)
            direction = delta/length
            r = start+x[:,None]*delta
            spatial = (k@r.T)/C_M_S
            tau = length/C_M_S
            # At coordinate r(s), outbound t_emit=t_rec-2*tau+s/c;
            # inbound t_emit=t_rec-s/c (s measured from the beam splitter).
            outbound = np.exp(-2j*np.pi*f*(spatial+(2-x)*tau))
            inbound = np.exp(-2j*np.pi*f*(spatial+x*tau))
            transfer = (outbound+inbound)@w/2
            ud,vd = u@direction,v@direction
            result[:,i,0] += sign*transfer*(ud**2-vd**2)/2
            result[:,i,1] += sign*transfer*ud*vd
    return result


def directional_reference(geometry, frequencies_hz, *, k,u,v,frame_id, basis="detector", n_path=32):
    if not isinstance(geometry,StaticNetworkGeometry) or geometry.frame_id!=frame_id:
        raise ValueError("sky and geometry frame mismatch")
    f = _frequency(frequencies_hz,6,1,DEFAULT_OUTPUT_BYTES)
    k,u,v = _frame(k,u,v)
    if type(n_path) is not int or not 2<=n_path<=128:
        raise ValueError("path quadrature resolution outside [2,128]")
    r = np.stack([_path_integral(geometry,hz,k[None,:],u[None,:],v[None,:],n_path)[0] for hz in f])
    return triangle_basis_matrix()@r if _basis(basis) else r


def isotropic_reference(geometry, frequencies_hz, sky, *, basis="detector", n_path=32):
    from gw_core.sky import SkyQuadrature
    if (not isinstance(geometry,StaticNetworkGeometry) or not isinstance(sky,SkyQuadrature)
            or geometry.frame_id!=sky.frame_id or len(sky.k)>16384):
        raise ValueError("compatible bounded quadrature required")
    if type(n_path) is not int or not 2<=n_path<=128:
        raise ValueError("path quadrature resolution outside [2,128]")
    f = _frequency(frequencies_hz,9,1,DEFAULT_OUTPUT_BYTES)
    null=_basis(basis)
    result=[]
    for hz in f:
        r=_path_integral(geometry,hz,sky.k,sky.u,sky.v,n_path)
        if null:
            r=triangle_basis_matrix() @ r
        result.append(np.einsum("dip,djp,d->ij",r,r.conj(),sky.weights/(8*np.pi)))
    return np.asarray(result)
