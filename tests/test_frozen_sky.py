# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest

import numpy as np
from gw_core.sky import gauss_legendre_sky
from et_instrument.finite_arm import historical_triangle, StaticNetworkGeometry
from et_instrument.finite_arm_reference import directional_reference
from et_instrument.frozen_sky import FrozenSkyTransfer

HAS_NATIVE=importlib.util.find_spec("et_instrument_rust_native") is not None


class FrozenSkyTests(unittest.TestCase):
    def setUp(self):
        if not HAS_NATIVE:
            if os.environ.get("ET_REQUIRE_RUST")=="1":
                self.fail("Rust ET response required")
            self.skipTest("Rust extension unavailable")
        g=historical_triangle()
        p=g.positions_m.copy()
        p[0,1]=p[0,0]+.8*(p[0,1]-p[0,0])
        self.g=StaticNetworkGeometry(p,g.frame_id,"controlled-unequal")
        self.sky=gauss_legendre_sky(3,8,frame_id=g.frame_id)
        self.f=np.array([9.,100.,1000.,3000.])

    def test_exact_complex_projection_and_worker_identity(self):
        shape=(len(self.f),len(self.sky.k),2)
        rng=np.random.default_rng(42)
        z=rng.standard_normal(shape)+1j*rng.standard_normal(shape)
        for basis in ("detector","null"):
            transfer=FrozenSkyTransfer(self.g,self.f,self.sky,basis,workers=4)
            self.assertEqual(transfer.transfer_bytes,96*len(self.f)*len(self.sky.k))
            expected=np.zeros((len(self.f),3),complex)
            for i,(k,u,v) in enumerate(zip(self.sky.k,self.sky.u,self.sky.v)):
                r=directional_reference(self.g,self.f,k=k,u=u,v=v,
                                        frame_id=self.g.frame_id,basis=basis)
                expected+=np.einsum("fcp,fp->fc",r,z[:,i])
            actual=transfer.project(z,workers=4)
            np.testing.assert_allclose(actual,expected,rtol=3e-13,atol=2e-13)
            self.assertTrue(np.array_equal(transfer.project(z,workers=1),actual))
            other=FrozenSkyTransfer(self.g,self.f,self.sky,basis,workers=1)
            self.assertTrue(np.array_equal(other.project(z),actual))
            self.assertFalse(actual.flags.writeable)
            np.testing.assert_array_equal(transfer.project(np.zeros(shape)),0.)

    def test_invalid_budget_dimensions_and_nonfinite(self):
        shape=(len(self.f),len(self.sky.k),2)
        limit=96*len(self.f)*len(self.sky.k)
        with self.assertRaises(ValueError):
            FrozenSkyTransfer(self.g,self.f,self.sky,max_transfer_bytes=limit-1)
        with self.assertRaises(ValueError):
            FrozenSkyTransfer(self.g,[0.,1.],self.sky)
        with self.assertRaises(ValueError):
            FrozenSkyTransfer(self.g,self.f,gauss_legendre_sky(3,8))
        t=FrozenSkyTransfer(self.g,self.f,self.sky,max_transfer_bytes=limit)
        z=np.zeros(shape,complex)
        with self.assertRaises(ValueError):
            t.project(z,max_projection_bytes=z.nbytes+96*len(self.f)-1)
        with self.assertRaises(ValueError):
            t.project(z[:,:,:1])
        z[0,0,0]=np.inf
        with self.assertRaises(ValueError):
            t.project(z)
