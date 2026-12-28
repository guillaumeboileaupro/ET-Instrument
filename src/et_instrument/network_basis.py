# SPDX-License-Identifier: GPL-3.0-only
"""Co-located triangular network basis and correlated spectral noise."""
import numpy as np

from gw_core.spectral_matrix import SpectralMatrix

from .geometry import triangle_tensors


def triangle_basis_matrix() -> np.ndarray:
    """D12=(1,-1,0)/sqrt(2), D123=(1,1,-2)/sqrt(6), N=(1,1,1)/sqrt(3)."""
    return np.array([[1, -1, 0], [1, 1, -2], [1, 1, 1]]) / (
        np.sqrt([2, 6, 3])[:, None]
    )


def triangle_basis_tensors(orientation_rad: float = 0.) -> np.ndarray:
    """Transform long-wavelength cyclic detector tensors into D12,D123,N."""
    tensors = np.asarray(triangle_tensors(orientation_rad))
    return np.einsum("ab,bij->aij", triangle_basis_matrix(), tensors)


def triangle_basis_spectrum(spectrum: SpectralMatrix) -> SpectralMatrix:
    """Transform calibrated same-unit ET channels, including correlated noise.

    The N channel cancels the modeled co-located long-wavelength signal,
    not instrumental noise or arbitrary finite-arm signals.
    """
    if spectrum.channels != ("ET1", "ET2", "ET3"):
        raise ValueError("expected ordered cyclic ET1, ET2, ET3 channels")
    return spectrum.project(triangle_basis_matrix(), ("D12", "D123", "N"))
