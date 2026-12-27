# SPDX-License-Identifier: GPL-3.0-only
import math
import unittest

from et_instrument.geometry import contract_response, michelson_tensor, triangle_tensors
from et_instrument.noise import (
    combine_independent_psd, sum_independent_psd, velocity_asd_to_displacement_psd,
)


class GeometryTests(unittest.TestCase):
    def test_right_angle(self):
        self.assertEqual(michelson_tensor((2,0,0), (0,3,0)),
                         ((0.5,0,0),(0,-0.5,0),(0,0,0)))

    def test_triangle_normalization_and_null(self):
        strain = ((1.2,0.3,-0.1),(0.3,-0.4,0.7),(-0.1,0.7,-0.8))
        for angle in (0, 0.31, math.pi, 1e20):
            tensors = triangle_tensors(angle)
            for tensor in tensors:
                self.assertAlmostEqual(sum(tensor[i][i] for i in range(3)), 0)
                self.assertAlmostEqual(sum(x*x for row in tensor for x in row), 3/8)
                for i in range(3):
                    for j in range(3):
                        self.assertEqual(tensor[i][j], tensor[j][i])
            self.assertAlmostEqual(sum(contract_response(t, strain) for t in tensors), 0,
                                   delta=1e-14)
            for i in range(3):
                for j in range(3):
                    self.assertAlmostEqual(sum(t[i][j] for t in tensors), 0, delta=1e-14)

    def test_rotation(self):
        base, rotated = triangle_tensors()[0], triangle_tensors(math.pi/2)[0]
        self.assertAlmostEqual(rotated[0][0], base[1][1])
        self.assertAlmostEqual(rotated[0][1], -base[0][1])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            michelson_tensor((0,0,0), (1,0,0))
        with self.assertRaises(ValueError):
            triangle_tensors(math.nan)
        with self.assertRaises(ValueError):
            contract_response(triangle_tensors()[0], ((1,),))


class NoiseTests(unittest.TestCase):
    def test_independent_channels(self):
        self.assertAlmostEqual(combine_independent_psd([2, 2]), 1)
        self.assertAlmostEqual(combine_independent_psd([2, 6]), 1.5)
        self.assertEqual(combine_independent_psd([1e-310, 2e-310]), 1e-310/1.5)

    def test_add_and_convert(self):
        self.assertEqual(sum_independent_psd([1, 0, 3]), 4)
        self.assertAlmostEqual(velocity_asd_to_displacement_psd(2, 4*math.pi), 1)
        self.assertEqual(velocity_asd_to_displacement_psd(10, 0), 0)

    def test_invalid(self):
        for values in ([], [0], [1, math.nan], [-1, 2]):
            with self.assertRaises(ValueError):
                combine_independent_psd(values)
        with self.assertRaises(ValueError):
            sum_independent_psd([math.nan])
        with self.assertRaises(ValueError):
            velocity_asd_to_displacement_psd(0, 1)
