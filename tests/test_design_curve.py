# SPDX-License-Identifier: GPL-3.0-only
import hashlib
from pathlib import Path
import tempfile
import unittest

import numpy as np

from et_instrument.design_curve import CurveQuantity, read_design_curve


class TestDesignCurve(unittest.TestCase):
    def test_unit_conversion_and_domain(self):
        # Numerical unit test only, not a physical ET curve.
        data = b"1 1e-23\n10 1e-24\n100 1e-25\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"numerical-test.txt"
            path.write_bytes(data)
            kwargs = dict(frequency_column=0, value_column=1,
                          quantity=CurveQuantity.STRAIN_ASD, configuration="numerical-test",
                          source="synthetic unit test", expected_sha256=hashlib.sha256(data).hexdigest())
            curve = read_design_curve(path, **kwargs)
            np.testing.assert_allclose(curve.strain_psd, [1e-46, 1e-48, 1e-50], rtol=1e-14, atol=0)
            np.testing.assert_allclose(curve.evaluate(np.array([np.sqrt(10)])),
                                       [1e-47], rtol=1e-13, atol=0)
            with self.assertRaises(ValueError):
                curve.evaluate(np.array([0.]))
            with self.assertRaises(ValueError):
                read_design_curve(path, **(kwargs | {"expected_sha256": "0"*64}))
            with self.assertRaises(ValueError):
                read_design_curve(path, **(kwargs | {"quantity": "m/s/sqrt(Hz)"}))
