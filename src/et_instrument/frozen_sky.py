# SPDX-License-Identifier: GPL-3.0-only
"""Explicit bounded native contraction of frozen independent sky modes."""
from dataclasses import dataclass, field

import numpy as np
from gw_core.sky import SkyQuadrature
from .finite_arm import StaticNetworkGeometry, DETECTOR_CHANNELS, NULL_BASIS_CHANNELS, _basis, _real

DEFAULT_TRANSFER_BYTES=128*1024**2
DEFAULT_PROJECTION_BYTES=64*1024**2


@dataclass(frozen=True,eq=False)
class FrozenSkyTransfer:
    geometry: StaticNetworkGeometry
    frequencies_hz: np.ndarray
    sky: SkyQuadrature
    basis: str="detector"
    workers: int=1
    max_transfer_bytes: int=DEFAULT_TRANSFER_BYTES
    _native: object=field(init=False,repr=False)

    def __post_init__(self):
        if (not isinstance(self.geometry,StaticNetworkGeometry) or
                not isinstance(self.sky,SkyQuadrature) or
                self.geometry.frame_id!=self.sky.frame_id or len(self.sky.k)>1_000_000):
            raise ValueError("compatible quadrature and geometry required")
        f=_real(self.frequencies_hz)
        if f.ndim!=1 or not len(f) or np.any(f<=0) or np.any(np.diff(f)<=0):
            raise ValueError("positive increasing frequency grid required")
        if type(self.workers) is not int or not 1<=self.workers<=32:
            raise ValueError("workers outside [1,32]")
        required=96*len(f)*len(self.sky.k)
        if type(self.max_transfer_bytes) is not int or self.max_transfer_bytes<required:
            raise ValueError("native transfer exceeds budget")
        try:
            from et_instrument_rust_native import NativeFrozenSkyTransfer
        except ImportError as exc:
            raise RuntimeError("install the pinned Rust ET extension") from exc
        nodes=list(zip(self.sky.k.tolist(),self.sky.u.tolist(),self.sky.v.tolist(),self.sky.weights.tolist()))
        native=NativeFrozenSkyTransfer(self.geometry.positions_m.tolist(),f.tolist(),nodes,
                                       _basis(self.basis),self.workers,self.max_transfer_bytes)
        object.__setattr__(self,"frequencies_hz",np.frombuffer(f.astype("<f8").tobytes(),dtype="<f8"))
        object.__setattr__(self,"_native",native)

    @property
    def transfer_bytes(self):
        return self._native.transfer_bytes

    @property
    def channels(self):
        return NULL_BASIS_CHANNELS if self.basis=="null" else DETECTOR_CHANNELS

    def project(self,coefficients,*,workers=1,max_projection_bytes=DEFAULT_PROJECTION_BYTES):
        """Return (frequency,channel) complex coefficients; no added sky weights."""
        shape=(len(self.frequencies_hz),len(self.sky.k),2)
        required=32*shape[0]*shape[1]+96*shape[0]
        if type(workers) is not int or not 1<=workers<=32:
            raise ValueError("workers outside [1,32]")
        if type(max_projection_bytes) is not int or max_projection_bytes<required:
            raise ValueError("native projection exceeds budget")
        c=np.asarray(coefficients,dtype="<c16",order="C")
        if c.shape!=shape:
            raise ValueError("expected frequency, ordered sky node, plus/cross coefficients")
        raw=self._native.project(c.tobytes(order="C"),workers,max_projection_bytes)
        return np.frombuffer(raw,dtype="<c16").reshape(len(self.frequencies_hz),3)
