# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest

import numpy as np
from gw_core.sky import gauss_legendre_sky, SkyQuadrature
from et_instrument.geometry import triangle_tensors
from et_instrument.finite_arm import (
    historical_triangle, StaticNetworkGeometry, directional_response, isotropic_response,
    normalized_overlap,
)
from et_instrument.finite_arm_reference import directional_reference, isotropic_reference
from et_instrument.network_basis import triangle_basis_matrix

HAS_NATIVE=importlib.util.find_spec("et_instrument_rust_native") is not None


def direction(k,u):
    k=np.asarray(k,dtype=float);k/=np.linalg.norm(k)
    u=np.asarray(u,dtype=float);u-=k*(u@k);u/=np.linalg.norm(u)
    return dict(k=k,u=u,v=np.cross(k,u))


class ReferenceTest(unittest.TestCase):
    def setUp(self):
        self.g=historical_triangle()
        self.sky=gauss_legendre_sky(12,24,frame_id=self.g.frame_id)

    def test_long_wavelength_isotropic_normalization(self):
        d=np.asarray(triangle_tensors())
        expected=(2/5)*np.einsum("iab,jab->ij",d,d)
        result=isotropic_reference(self.g,[0.],self.sky)[0]
        np.testing.assert_allclose(result,expected,rtol=0,atol=2e-15)
        np.testing.assert_allclose(result, .15*(1.5*np.eye(3)-.5),rtol=0,atol=2e-15)
        np.testing.assert_allclose(self.g.low_frequency_auto_response(),.15,rtol=0,atol=2e-15)

    def test_geometry_identity_and_invalid_contract(self):
        self.assertFalse(self.g.positions_m.flags.writeable)
        self.assertNotEqual(self.g.identity(),historical_triangle(orientation_rad=.1).identity())
        a=self.g.positions_m.copy();a[0,1]=a[0,0]
        with self.assertRaises(ValueError):
            StaticNetworkGeometry(a,self.g.frame_id,"invalid")
        with self.assertRaises(ValueError):
            isotropic_reference(self.g,[1.],gauss_legendre_sky(4,8))
        with self.assertRaises(ValueError):
            directional_reference(self.g,[1.],frame_id=self.g.frame_id,k=[0,0,1],
                                  u=[1,0,0],v=[0,-1,0])

    def test_absolute_phase_and_unequal_arms(self):
        g=self.g
        # deliberately break shared-edge equality with explicit physical endpoints
        p=g.positions_m.copy();p[0,1]=p[0,0]+.73*(p[0,1]-p[0,0])
        p[1,2]=p[1,0]+1.19*(p[1,2]-p[1,0])
        g=StaticNetworkGeometry(p,g.frame_id,"unequal-arm-test")
        args=direction([.4,.7,-.5],[1.,0.,0.]);args["frame_id"]=g.frame_id
        f=np.array([0.,.1,100.,1000.,10000.])
        r=directional_reference(g,f,**args)
        shift=np.array([12345.,-6789.,2345.])
        shifted=StaticNetworkGeometry(p+shift,g.frame_id,"translated")
        phase=np.exp(-2j*np.pi*f*(args["k"]@shift)/299792458.)
        np.testing.assert_allclose(directional_reference(shifted,f,**args),r*phase[:,None,None],
                                   rtol=2e-13,atol=2e-15)


class NativeTest(unittest.TestCase):
    def setUp(self):
        if not HAS_NATIVE:
            if os.environ.get("ET_REQUIRE_RUST")=="1":
                self.fail("Rust ET response required")
            self.skipTest("Rust extension not compiled")
        self.g=historical_triangle()
        self.sky=gauss_legendre_sky(12,24,frame_id=self.g.frame_id)

    def test_directional_oracle_unequal_arms_collinear_sky_and_workers(self):
        p=self.g.positions_m.copy();p[0,1]=p[0,0]+.73*(p[0,1]-p[0,0])
        g=StaticNetworkGeometry(p,self.g.frame_id,"unequal")
        f=[0.,.1,10.,100.,1000.,10000.]
        collinear=p[0,1]-p[0,0]
        for k,u in (([0,0,1],[1,0,0]),([.4,.7,-.5],[1,0,0]),(collinear,[0,0,1]),(-collinear,[0,0,1])):
            args=dict(**direction(k,u),frame_id=g.frame_id)
            for basis in ("detector","null"):
                a=directional_response(g,f,**args,basis=basis,workers=1)
                b=directional_response(g,f,**args,basis=basis,workers=4)
                self.assertTrue(np.array_equal(a,b))
                expected=directional_reference(g,f,**args,basis=basis,n_path=48)
                np.testing.assert_allclose(a,expected,rtol=3e-13,atol=5e-15)
                self.assertFalse(a.flags.writeable)

    def test_isotropic_oracle_basis_and_normalized_orf(self):
        f=[0.,.1,10.,100.,1000.,8000.]
        c=isotropic_response(self.g,f,self.sky,workers=1)
        p=isotropic_response(self.g,f,self.sky,workers=4)
        self.assertTrue(np.array_equal(c.values,p.values))
        oracle=isotropic_reference(self.g,f,self.sky,n_path=48)
        np.testing.assert_allclose(c.values,oracle,rtol=3e-13,atol=5e-15)
        np.testing.assert_allclose(normalized_overlap(c,self.g)[0],1.5*np.eye(3)-.5,atol=2e-14)
        n=isotropic_response(self.g,f,self.sky,basis="null",workers=4)
        nref=isotropic_reference(self.g,f,self.sky,basis="null",n_path=48)
        np.testing.assert_allclose(n.values,nref,rtol=3e-13,atol=5e-15)
        w=triangle_basis_matrix()
        np.testing.assert_allclose(n.values,w@c.values@w.T,atol=5e-15,rtol=3e-13)
        self.assertLess(n.values[0,2,2].real,1e-30)
        self.assertGreater(n.values[-1,2,2].real,1e-7)
        self.assertGreaterEqual(n.values[:,2,2].real.min(),0)
        self.assertEqual(c.geometry_id,self.g.identity())
        self.assertEqual(c.sky_id,self.sky.identity())

    def test_covariance_translation_and_polarization_invariance(self):
        f=[3.,100.,3000.]
        c=isotropic_response(self.g,f,self.sky)
        translated=StaticNetworkGeometry(self.g.positions_m+[1000.,-2000.,900.],
                                         self.g.frame_id,"translated")
        a=isotropic_response(translated,f,self.sky)
        angle=.41
        u=np.cos(angle)*self.sky.u+np.sin(angle)*self.sky.v
        v=-np.sin(angle)*self.sky.u+np.cos(angle)*self.sky.v
        s=SkyQuadrature(self.sky.k,u,v,self.sky.weights,self.sky.frame_id)
        b=isotropic_response(self.g,f,s)
        np.testing.assert_allclose(a.values,c.values,atol=2e-15,rtol=3e-13)
        np.testing.assert_allclose(b.values,c.values,atol=2e-15,rtol=3e-13)

    def test_reject_invalid_frequencies_budget_frames_and_workers(self):
        for f in ([],[-1.],[2.,1.],[1.,1.],[np.nan]):
            with self.assertRaises(ValueError):
                isotropic_response(self.g,f,self.sky)
        with self.assertRaises(ValueError):
            isotropic_response(self.g,[1.],self.sky,max_output_bytes=287)
        with self.assertRaises(ValueError):
            isotropic_response(self.g,[1.],self.sky,workers=33)
        with self.assertRaises(ValueError):
            isotropic_response(self.g,[1.],gauss_legendre_sky(2,4))
        with self.assertRaises(ValueError):
            normalized_overlap(isotropic_response(self.g,[1.],self.sky,basis="null"),self.g)
