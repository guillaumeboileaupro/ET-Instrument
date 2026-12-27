# SPDX-License-Identifier: GPL-3.0-only
"""Long-wavelength, co-located equilateral triangle reference geometry."""
from math import cos, isfinite, pi, sin, sqrt
from typing import Sequence

Vector = tuple[float, float, float]
Tensor = tuple[Vector, Vector, Vector]


def _unit(vector: Sequence[float]) -> Vector:
    if len(vector) != 3 or not all(isfinite(x) for x in vector):
        raise ValueError("arm direction must contain three finite components")
    scale = max(abs(x) for x in vector)
    if scale == 0:
        raise ValueError("arm direction cannot vanish")
    x, y, z = (v / scale for v in vector)
    norm = sqrt(x*x + y*y + z*z)
    return x/norm, y/norm, z/norm


def michelson_tensor(first: Sequence[float], second: Sequence[float]) -> Tensor:
    """Dimensionless detector tensor with the first arm's sign positive."""
    u, v = _unit(first), _unit(second)
    return tuple(tuple((a*b-c*d)/2 for b, d in zip(u, v))
                 for a, c in zip(u, v))


def triangle_tensors(orientation_rad: float = 0.0) -> tuple[Tensor, ...]:
    """Three cyclic differential-arm tensors in the xy plane.

    This neglects inter-vertex propagation delays and finite-arm response.
    Orientation is a counterclockwise rotation of the first vertex from +x.
    The channel signs follow the cyclic vertex ordering.
    """
    if not isfinite(orientation_rad):
        raise ValueError("orientation must be finite")
    angle = orientation_rad % (2*pi)
    vertices = [(cos(angle+2*pi*i/3), sin(angle+2*pi*i/3), 0.0)
                for i in range(3)]
    result = []
    for i, vertex in enumerate(vertices):
        forward = tuple(a-b for a, b in zip(vertices[(i+1)%3], vertex))
        backward = tuple(a-b for a, b in zip(vertices[(i-1)%3], vertex))
        result.append(michelson_tensor(forward, backward))
    return tuple(result)


def contract_response(detector: Tensor, strain: Sequence[Sequence[float]]) -> float:
    """Contract a detector tensor with a real strain tensor, D_ij h_ij."""
    for tensor in (detector, strain):
        if len(tensor) != 3 or any(len(row) != 3 for row in tensor):
            raise ValueError("expected a 3 by 3 tensor")
        if not all(isfinite(x) for row in tensor for x in row):
            raise ValueError("tensor components must be finite")
    return sum(detector[i][j]*strain[i][j] for i in range(3) for j in range(3))
