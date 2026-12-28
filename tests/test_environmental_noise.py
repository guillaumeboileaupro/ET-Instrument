# SPDX-License-Identifier: GPL-3.0-only
import unittest

import numpy as np

from et_instrument.environmental_noise import DisplacementDriver, environmental_covariance
from et_instrument.network_basis import triangle_basis_spectrum
from gw_core.contracts import FrequencyAxis
from gw_core.stochastic import coherence


class EnvironmentalNoiseTests(unittest.TestCase):
    def setUp(self):
        self.axis = FrequencyAxis((5.,10.,20.))
        self.independent = np.array([[1.,2.,3.],[2.,3.,4.],[1.,1.,2.]])*1e-46
        f = np.array(self.axis.frequencies_hz)
        self.transfer = np.exp(-2j*np.pi*f[:,None]*np.array([0.,0.01,0.025]))*np.array(
            [1.,2.,-0.5])*1e-4

    def test_velocity_conversion_and_multi_driver_covariance(self):
        velocity = np.array([1.,2.,4.])*1e-18
        driver = DisplacementDriver.from_velocity_asd("field 1",self.axis,velocity,self.transfer)
        expected_psd = (velocity/(2*np.pi*np.array(self.axis.frequencies_hz)))**2
        np.testing.assert_allclose(driver.displacement_psd,expected_psd,rtol=1e-14)
        other = DisplacementDriver("field 2",self.axis,expected_psd*2,self.transfer.conj())
        spectrum = environmental_covariance(self.axis,self.independent,(driver,other))
        for k in range(3):
            expected = np.diag(self.independent[k])+expected_psd[k]*np.outer(
                self.transfer[k],self.transfer[k].conj())+2*expected_psd[k]*np.outer(
                self.transfer[k].conj(),self.transfer[k])
            np.testing.assert_allclose(spectrum.values[k],expected,rtol=1e-14,atol=1e-59)
            self.assertGreater(np.linalg.eigvalsh(spectrum.values[k]).min(),0.)
        c,mask = coherence(spectrum)
        self.assertTrue(mask.all())
        self.assertGreater(abs(c[0,0,1].imag),0.)
        self.assertTrue(np.all(np.abs(c)<=1+1e-12))

    def test_null_noise_power_and_antiphase_driver(self):
        # A driver coupling (1,-1,0) cancels from the null channel;
        # a common in-phase driver (1,1,1) reinforces it.
        p = np.full(3,1e-38)
        anti = DisplacementDriver("antisymmetric",self.axis,p,
                                   np.tile([1.,-1.,0.],(3,1))*1e-4)
        common = DisplacementDriver("common",self.axis,p,
                                     np.ones((3,3))*1e-4)
        independent = triangle_basis_spectrum(environmental_covariance(
            self.axis,self.independent,()))
        a = triangle_basis_spectrum(environmental_covariance(self.axis,self.independent,(anti,)))
        b = triangle_basis_spectrum(environmental_covariance(self.axis,self.independent,(common,)))
        np.testing.assert_allclose(a.values[:,2,2],independent.values[:,2,2],rtol=1e-14)
        np.testing.assert_allclose(b.values[:,2,2]-independent.values[:,2,2],
                                   3e-46,rtol=1e-14,atol=1e-59)

    def test_grid_metadata_and_invalid_driver(self):
        d = DisplacementDriver("field",self.axis,np.ones(3),self.transfer)
        with self.assertRaises(ValueError):
            environmental_covariance(self.axis,self.independent,(d,d))
        other = FrequencyAxis((5.,10.,21.))
        with self.assertRaises(ValueError):
            environmental_covariance(other,self.independent,(d,))
        with self.assertRaises(ValueError):
            DisplacementDriver("bad",self.axis,-np.ones(3),self.transfer)
        with self.assertRaises(ValueError):
            DisplacementDriver.from_velocity_asd("bad",FrequencyAxis((0.,5.,10.)),
                                                np.ones(3),self.transfer)
