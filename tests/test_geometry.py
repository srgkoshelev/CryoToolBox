"""Geometry helpers."""

import unittest
from math import pi

import CryoToolBox as ctb
from tests.common import setUpModule, u


class geometry(unittest.TestCase):
    def test_circle_area(self):
        D = 1 * u.inch
        A = pi * D**2 / 4
        self.assertEqual(A, ctb.geometry.circle_area(D))

    def test_cylinder_volume(self):
        D = 1 * u.inch
        H = 10 * u.inch
        A = pi * D**2 / 4
        V = A * H
        self.assertEqual(V, ctb.geometry.cylinder_volume(D, H))
