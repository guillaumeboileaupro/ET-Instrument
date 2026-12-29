# SPDX-License-Identifier: GPL-3.0-only
"""Static finite-light-time bare-Michelson fractional-arm response.

Wave convention h(t-k.x/c), channel signs first minus second arm; no optical
cavities/calibration, site inference or implicit current ET design.
"""
from dataclasses import dataclass
import hashlib
import json

import numpy as np
from gw_constants import ET_TRIANGLE_2020_ARM_M
from gw_core.sky import SkyQuadrature

DETECTOR_CHANNELS = ("ET1", "ET2", "ET3")
NULL_BASIS_CHANNELS = ("D12", "D123", "N")
MAX_SKY_NODES = 1_000_000
DEFAULT_OUTPUT_BYTES = 64 * 1024**2
MODEL_ID = "static-bare-michelson-roundtrip-v1"


def _real(a):
    if np.iscomplexobj(a):
        raise ValueError("real input required")
    x = np.asarray(a, dtype=float)
    if not np.isfinite(x).all():
        raise ValueError("finite input required")
    return x


def _immutable(a):
    return np.frombuffer(a.tobytes(order="C"), dtype=a.dtype).reshape(a.shape)


@dataclass(frozen=True, eq=False)
class StaticNetworkGeometry:
    """Three ordered Michelsons, each (vertex, positive endpoint, negative endpoint).

    Cartesian positions in metres, all in frame_id. design_id is a caller's
    explicit provenance label, not a claim of as-built detector geometry.
    Independently normalized fractional light travel times allow unequal arms.
    """
    positions_m: np.ndarray
    frame_id: str
    design_id: str

    def __post_init__(self):
        p = _real(self.positions_m)
        if p.shape != (3, 3, 3):
            raise ValueError("expected three vertices and two endpoints per Michelson")
        if any(not isinstance(s, str) or not s.strip() for s in (self.frame_id, self.design_id)):
            raise ValueError("explicit frame and design identities required")
        d = p[:, 1:] - p[:, :1]
        l = np.linalg.norm(d, axis=-1)
        if not np.isfinite(l).all() or np.any(l <= 0):
            raise ValueError("finite nonzero arm lengths required")
        a = d/l[..., None]
        if np.any(np.linalg.norm(np.cross(a[:, 0], a[:, 1]), axis=-1) <= 1e-12):
            raise ValueError("noncollinear arms required")
        object.__setattr__(self, "positions_m", _immutable(p))

    def identity(self):
        meta = json.dumps([MODEL_ID, self.frame_id, self.design_id, DETECTOR_CHANNELS],
                          ensure_ascii=False, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(meta+b"\n"+self.positions_m.astype("<f8").tobytes()).hexdigest()

    def low_frequency_auto_response(self):
        """Physical isotropic long-wavelength response, one per detector.

        R_ii(0) = (2/5) D_i:D_i; no normalized overlap convention is applied.
        """
        d = self.positions_m[:, 1:] - self.positions_m[:, :1]
        a = d/np.linalg.norm(d, axis=-1)[..., None]
        return np.sum(np.cross(a[:, 0], a[:, 1])**2, axis=-1)/5


def historical_triangle(*, orientation_rad=0., frame_id="et_ideal_local_cartesian"):
    """Historical ideal 10 km equilateral model, not ET2026a or as-built geometry."""
    if not np.isfinite(orientation_rad):
        raise ValueError("finite triangle orientation required")
    theta = orientation_rad % (2*np.pi)+2*np.pi*np.arange(3)/3
    radius = ET_TRIANGLE_2020_ARM_M/np.sqrt(3)
    p = radius*np.column_stack((np.cos(theta), np.sin(theta), np.zeros(3)))
    positions = np.stack((p, np.roll(p, -1, axis=0), np.roll(p, 1, axis=0)), axis=1)
    return StaticNetworkGeometry(positions, frame_id, "ET-triangle-2020-ideal-10km")


def _frequency(frequencies_hz, components, workers, max_output_bytes):
    f = _real(frequencies_hz)
    if f.ndim != 1 or not len(f) or np.any(f < 0) or np.any(np.diff(f) <= 0):
        raise ValueError("nonnegative strictly increasing frequency grid required")
    if type(workers) is not int or not 1 <= workers <= 32:
        raise ValueError("workers outside [1,32]")
    if type(max_output_bytes) is not int or max_output_bytes < 2*16*components*len(f):
        raise ValueError("native output and serialization exceed budget")
    return f


def _basis(basis):
    if basis not in ("detector", "null"):
        raise ValueError("basis must be detector or null")
    return basis == "null"


def _frame(k, u, v):
    rows = _real([u, v, k])
    if (rows.shape != (3, 3)
            or not np.allclose(rows@rows.T, np.eye(3), rtol=0, atol=1e-12)
            or not np.allclose(np.cross(rows[0], rows[1]), rows[2], rtol=0, atol=1e-12)):
        raise ValueError("right-handed orthonormal polarization frame required")
    return rows[2], rows[0], rows[1]


def _native(geometry):
    if not isinstance(geometry, StaticNetworkGeometry):
        raise ValueError("expected StaticNetworkGeometry")
    try:
        from et_instrument_rust_native import NativeGeometry
    except ImportError as exc:
        raise RuntimeError("Rust response unavailable; install native/python explicitly") from exc
    return NativeGeometry(geometry.positions_m.tolist())


def directional_response(geometry, frequencies_hz, *, k, u, v, frame_id,
                         basis="detector", workers=1, max_output_bytes=DEFAULT_OUTPUT_BYTES):
    """Native complex128 F[f,channel,polarization], referenced to frame origin."""
    if not isinstance(geometry, StaticNetworkGeometry) or geometry.frame_id != frame_id:
        raise ValueError("sky and geometry frame mismatch")
    f = _frequency(frequencies_hz, 6, workers, max_output_bytes)
    k, u, v = _frame(k, u, v)
    encoded = _native(geometry).directional(f.tolist(), k.tolist(), u.tolist(), v.tolist(),
                                            _basis(basis), workers, max_output_bytes)
    return np.frombuffer(encoded, dtype="<c16").reshape(len(f), 3, 2)


@dataclass(frozen=True, eq=False)
class IsotropicResponse:
    """Dimensionless response R, not a PSD; multiply by total one-sided S_h."""
    frequencies_hz: np.ndarray
    channels: tuple[str, ...]
    values: np.ndarray
    geometry_id: str
    sky_id: str
    frame_id: str
    design_id: str
    model_id: str = MODEL_ID

    def __post_init__(self):
        f = _frequency(self.frequencies_hz, 9, 1, 2*144*len(self.frequencies_hz))
        r = np.asarray(self.values, dtype=np.complex128)
        if (self.channels not in (DETECTOR_CHANNELS, NULL_BASIS_CHANNELS)
                or r.shape != (len(f), 3, 3) or not np.isfinite(r).all()
                or self.model_id != MODEL_ID
                or any(not isinstance(s,str) or not s.strip()
                       for s in (self.geometry_id,self.sky_id,self.frame_id,self.design_id))):
            raise ValueError("invalid response contract")
        scale = np.maximum(np.max(np.abs(r), axis=(1, 2)), np.finfo(float).tiny)
        h = r/scale[:,None,None]
        if (np.max(np.abs(h-h.conj().swapaxes(1,2)))>1e-12
                or np.min(np.linalg.eigvalsh((h+h.conj().swapaxes(1,2))/2)) < -1e-12):
            raise ValueError("response must be Hermitian positive semidefinite")
        object.__setattr__(self,"frequencies_hz",_immutable(f))
        object.__setattr__(self,"values",_immutable(r))


def isotropic_response(geometry, frequencies_hz, sky, *, basis="detector", workers=1,
                       max_output_bytes=DEFAULT_OUTPUT_BYTES):
    """Native R_ij = sum_d w_d/(8*pi) sum_p F_i^p conj(F_j^p).

    Output plus packed native serialization budget; caller-owned arrays,
    Python metadata/validation copies, sky tuples and thread stacks excluded.
    The latter are bounded by node/worker limits, not this byte budget.
    """
    if (not isinstance(geometry, StaticNetworkGeometry)
            or not isinstance(sky, SkyQuadrature) or sky.frame_id != geometry.frame_id
            or len(sky.k)>MAX_SKY_NODES):
        raise ValueError("compatible shared sky quadrature and geometry required")
    f = _frequency(frequencies_hz, 9, workers, max_output_bytes)
    null_basis = _basis(basis)
    nodes = list(zip(sky.k.tolist(), sky.u.tolist(), sky.v.tolist(), sky.weights.tolist()))
    raw = _native(geometry).isotropic(f.tolist(), nodes, null_basis, workers, max_output_bytes)
    values = np.frombuffer(raw, dtype="<c16").reshape(len(f), 3, 3)
    labels = NULL_BASIS_CHANNELS if null_basis else DETECTOR_CHANNELS
    return IsotropicResponse(f, labels, values, geometry.identity(), sky.identity(),
                             geometry.frame_id, geometry.design_id)


def normalized_overlap(response, geometry):
    """Normalize detector R by fixed long-wavelength auto levels, never finite-f autos."""
    if (not isinstance(response, IsotropicResponse) or response.channels != DETECTOR_CHANNELS
            or not isinstance(geometry, StaticNetworkGeometry)
            or response.geometry_id != geometry.identity()):
        raise ValueError("matching detector-basis response and geometry required")
    scale = np.sqrt(geometry.low_frequency_auto_response())
    return response.values/(scale[:,None]*scale[None,:])
