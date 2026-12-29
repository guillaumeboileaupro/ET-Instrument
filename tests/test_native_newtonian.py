# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest

import numpy as np

from et_instrument.native_newtonian import (body_wave_strain_csd_native,
    rayleigh_strain_csd_native, isotropic_triangle_sgwb_csd_native)
from et_instrument.newtonian_reference import (body_wave_strain_csd,
    rayleigh_strain_csd, isotropic_triangle_sgwb_csd)

HAS_NATIVE=importlib.util.find_spec("et_instrument_native") is not None


class NativeNewtonianTests(unittest.TestCase):
    def setUp(self):
        if not HAS_NATIVE:
            if os.environ.get("ET_REQUIRE_NATIVE")=="1":
                self.fail("native ET extension required")
            self.skipTest("C++ extension not compiled")

    def test_complex_csd_parity_and_model_limits(self):
        f=np.geomspace(1,100,1024)
        c=1e-16*np.exp(1j*np.linspace(-np.pi,np.pi,len(f)))
        for p in (0.,1/3,1.):
            cfg=dict(density_kg_m3=2550.,p_fraction=p,arm_length_m=15000.)
            np.testing.assert_allclose(body_wave_strain_csd_native(f,c,**cfg),
                                       body_wave_strain_csd(f,c,**cfg),rtol=2e-14,atol=0.)
        # Rayleigh transfer crosses zero: scale the absolute discrepancy by
        # the max magnitude as well as a pointwise relative tolerance.
        for depth in (0.,100.,300.,1000.):
            cfg=dict(depth_m=depth,density_kg_m3=2550.,arm_length_m=15000.,gamma=.87)
            expected=rayleigh_strain_csd(f,c,**cfg)
            actual=rayleigh_strain_csd_native(f,c,**cfg)
            np.testing.assert_allclose(actual,expected,rtol=2e-10,
                                       atol=np.max(np.abs(expected))*2e-15)
            self.assertLess(np.max(np.abs(actual-expected))/np.max(np.abs(expected)),2e-13)
        self.assertTrue(np.all(body_wave_strain_csd_native(f,np.zeros_like(c))==0.))

    def test_sgwb_matrix_and_null(self):
        f=np.geomspace(.1,100,100)
        omega=np.linspace(0,1e-8,len(f))
        actual=isotropic_triangle_sgwb_csd_native(f,omega,hubble_s_inv=2.2e-18)
        expected=isotropic_triangle_sgwb_csd(f,omega,hubble_s_inv=2.2e-18)
        np.testing.assert_allclose(actual,expected,rtol=2e-14,atol=0.)
        scale=np.max(np.abs(actual),axis=(1,2))
        nonzero=scale>0
        norm=actual[nonzero]/scale[nonzero,None,None]
        np.testing.assert_allclose(norm@np.ones(3),0.,atol=1e-15)
        self.assertGreaterEqual(np.min(np.linalg.eigvalsh(norm)),-1e-14)

    def test_reject_invalid_contract(self):
        for f in ([0.,1.],[2.,1.],[1.,1.]):
            with self.assertRaises(ValueError):
                body_wave_strain_csd_native(f,[1j,1j])
        with self.assertRaises(ValueError):
            body_wave_strain_csd_native([1.],[1j],p_fraction=-1)
        with self.assertRaises(ValueError):
            rayleigh_strain_csd_native([.5],[1j],depth_m=0.)
        with self.assertRaises(ValueError):
            isotropic_triangle_sgwb_csd_native([1.],[-1.],hubble_s_inv=2.2e-18)
