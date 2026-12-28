# SPDX-License-Identifier: GPL-3.0-only
import unittest

import numpy as np

from et_instrument.geometry import triangle_tensors
from et_instrument.network_basis import (
    triangle_basis_matrix, triangle_basis_spectrum, triangle_basis_tensors,
)
from gw_core.contracts import FrequencyAxis, SampleAxis
from gw_core.spectral_matrix import SpectralMatrix, welch_matrix


class TriangleBasisTests(unittest.TestCase):
    def test_null_response_and_orthonormality(self):
        w = triangle_basis_matrix()
        np.testing.assert_allclose(w @ w.T, np.eye(3), atol=1e-15)
        for orientation in (0., 0.73, 2.4):
            tensors = np.asarray(triangle_tensors(orientation))
            expected = np.stack(((tensors[0]-tensors[1])/np.sqrt(2),
                                 (tensors[0]+tensors[1]-2*tensors[2])/np.sqrt(6),
                                 tensors.sum(axis=0)/np.sqrt(3)))
            np.testing.assert_allclose(triangle_basis_tensors(orientation), expected,
                                       atol=1e-15)
            np.testing.assert_allclose(expected[-1], 0, atol=1e-14)
            self.assertGreater(np.linalg.norm(expected[0]), 0)

    def test_unequal_correlated_complex_noise(self):
        vector = np.array([1+1j, 2-1j, -0.5+2j])
        c = np.outer(vector, vector.conj())+np.diag([1., 2., 4.])
        spec = SpectralMatrix(FrequencyAxis((20.,)), ("ET1", "ET2", "ET3"),
                              "strain", c[None]*1e-46)
        projected = triangle_basis_spectrum(spec)
        # Null PSD from sum of all auto and cross powers, divided by three.
        expected = c.sum().real/3*1e-46
        self.assertAlmostEqual(projected.values[0, 2, 2].real/expected, 1.)
        w = triangle_basis_matrix()
        np.testing.assert_allclose(projected.values[0], (w@c@w.T)*1e-46,
                                   rtol=1e-14, atol=1e-60)
        self.assertNotEqual(projected.values[0, 0, 1].imag, 0.)
        with self.assertRaises(ValueError):
            triangle_basis_spectrum(projected)

    def test_signal_injection_null_spectral_power(self):
        rng = np.random.default_rng(83)
        strain = rng.normal(size=(256, 3, 3))
        signal = np.einsum("tij,kij->tk", strain, np.array(triangle_tensors()))
        noise = rng.normal(size=signal.shape)*np.array([1., 2., 3.])
        axis = SampleAxis(64., len(signal))
        kwargs = dict(segment_samples=64, overlap_samples=32)
        signal_spec = triangle_basis_spectrum(welch_matrix(
            signal, axis, ("ET1", "ET2", "ET3"), "strain", **kwargs).spectrum)
        combined_spec = triangle_basis_spectrum(welch_matrix(
            signal+noise, axis, ("ET1", "ET2", "ET3"), "strain", **kwargs).spectrum)
        n = noise@triangle_basis_matrix()[-1]
        null_psd = welch_matrix(n[:, None], axis, ("N",), "strain", **kwargs).spectrum
        np.testing.assert_allclose(signal_spec.values[:, 2, 2], 0, atol=1e-15)
        np.testing.assert_allclose(combined_spec.values[:, 2, 2], null_psd.values[:, 0, 0],
                                   rtol=1e-12, atol=1e-15)
