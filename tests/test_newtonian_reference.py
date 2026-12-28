# SPDX-License-Identifier: GPL-3.0-only
import unittest
import numpy as np
from et_instrument.newtonian_reference import body_wave_strain_csd, isotropic_triangle_sgwb_csd
from et_instrument.geometry import triangle_tensors


class NewtonianReferenceTests(unittest.TestCase):
    def test_body_wave_units_and_phase(self):
        f = np.array([1., 2.])
        c = np.array([1e-16*(1+2j), 1e-16*(1+2j)])
        h = body_wave_strain_csd(f, c)
        expected = (4*np.pi*6.67430e-11*2800/3)**2 * 2 * c[0] / (1e8*(2*np.pi)**6)
        np.testing.assert_allclose(h[0]/expected, 1, rtol=1e-14)
        np.testing.assert_allclose(h[0]/h[1], 64, rtol=1e-14)
        self.assertEqual(np.angle(h[0]), np.angle(c[0]))
        with self.assertRaises(ValueError):
            body_wave_strain_csd(f, c, p_fraction=2)

    def test_sgwb_projection(self):
        f = np.array([10., 20.])
        c = isotropic_triangle_sgwb_csd(f, np.array([1e-9, 1e-9]), hubble_s_inv=2.2e-18)
        d = np.asarray(triangle_tensors()).reshape(3, 9)
        expected = 3*(2.2e-18)**2 * 1e-9 / (2*np.pi**2*f[0]**3) * (2/5)*(d @ d.T)
        np.testing.assert_allclose(c[0]/c[0,0,0], expected/expected[0,0], atol=1e-14)
        self.assertAlmostEqual(c[0,0,0]/expected[0,0], 1)
        np.testing.assert_allclose(c[0].sum(axis=1)/c[0,0,0], 0, atol=1e-14)
        self.assertAlmostEqual(c[0,0,0]/c[1,0,0], 8)

    def test_rayleigh_reference_depth(self):
        from et_instrument.newtonian_reference import rayleigh_strain_csd
        f = np.array([3., 10.])
        c = np.array([1e-16*(1+1j), 1e-16*(1+1j)])
        surface = rayleigh_strain_csd(f, c, depth_m=0)
        underground = rayleigh_strain_csd(f, c, depth_m=300)
        self.assertTrue(np.all(np.abs(underground) < np.abs(surface)))
        np.testing.assert_allclose(np.angle(surface), np.angle(c), atol=1e-14)
        with self.assertRaises(ValueError):
            rayleigh_strain_csd([0.5], [1e-16], depth_m=0)
