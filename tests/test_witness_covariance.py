# SPDX-License-Identifier: GPL-3.0-only
import importlib.util
import os
import unittest
import numpy as np

from gw_core.contracts import FrequencyAxis
from et_instrument.witness_covariance import newtonian_network
from et_instrument.newtonian_reference import body_wave_strain_csd, rayleigh_strain_csd

HAS_NATIVE=importlib.util.find_spec("et_instrument_native") is not None


class WitnessCovarianceTests(unittest.TestCase):
    def setUp(self):
        self.f=FrequencyAxis((3.,7.,20.))
        rng=np.random.default_rng(42)
        self.b=1e-8*(rng.normal(size=(3,4,2))+1j*rng.normal(size=(3,4,2)))
        self.m=rng.normal(size=(3,3,4))+1j*rng.normal(size=(3,3,4))

    def test_explicit_csd_contraction(self):
        p=body_wave_strain_csd(self.f.frequencies_hz,np.ones(3),density_kg_m3=2500.,
                               p_fraction=.25).real
        witness=self.b @ self.b.conj().swapaxes(1,2)
        expected=p[:,None,None]*(self.m @ witness @ self.m.conj().swapaxes(1,2))
        ref=newtonian_network(self.f,self.b,self.m,model="body",backend="reference",
                               density_kg_m3=2500.,p_fraction=.25)
        np.testing.assert_allclose(ref.values,expected,rtol=3e-14,atol=1e-60)

    def test_cpp_and_reference(self):
        if not HAS_NATIVE:
            if os.environ.get("ET_REQUIRE_NATIVE")=="1": self.fail("native module required")
            self.skipTest("C++ extension unavailable")
        for model,kwargs in (("body",dict(p_fraction=.25)),
                             ("rayleigh",dict(depth_m=300.,gamma=.87))):
            a=newtonian_network(self.f,self.b,self.m,model=model,backend="reference",
                                 density_kg_m3=2500.,**kwargs).values
            b=newtonian_network(self.f,self.b,self.m,model=model,backend="cpp",
                                 density_kg_m3=2500.,**kwargs).values
            np.testing.assert_allclose(a,b,rtol=2e-12,atol=np.max(abs(a))*2e-15)
            np.testing.assert_array_equal(b,b.conj().swapaxes(1,2))
            self.assertGreaterEqual(np.min(np.linalg.eigvalsh(b/np.max(abs(b)))),-1e-14)
        # Exact destructive interference of supplied common mode.
        b=np.ones((3,2,1))*1e-8
        m=np.broadcast_to([[1,-1],[1j,-1j],[1,1]],(3,3,2))
        c=newtonian_network(self.f,b,m,model="body",backend="cpp",
                              density_kg_m3=2500.,p_fraction=.25).values
        np.testing.assert_array_equal(c[:,:2,:],0.)
        with self.assertRaises(ValueError):
            newtonian_network(self.f,self.b,self.m,model="rayleigh",backend="cpp",
                              density_kg_m3=2500.,depth_m=-1.,gamma=.87)

    def test_invalid_axes_and_parameters(self):
        def run(b,m,**kwargs):
            return newtonian_network(self.f,b,m,model="body",backend="reference",
                                     density_kg_m3=2500.,**kwargs)
        for b,m in ((self.b[:2],self.m),(self.b,self.m[:,:,:3]),
                    (self.b*np.nan,self.m)):
            with self.assertRaises(ValueError): run(b,m,p_fraction=.25)
        with self.assertRaises(ValueError): run(self.b,self.m,p_fraction=.25,depth_m=0.)
