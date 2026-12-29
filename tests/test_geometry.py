"""Geometry helpers."""

import unittest
from math import pi

import CryoToolBox as ctb
from tests.common import ApproxTestCase, setUpModule, u


class geometry(ApproxTestCase):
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

    def test_circle_area_numbers(self):
        """0.785398 in2 for 1 inch, and the same area in mm2."""
        A = ctb.geometry.circle_area(1 * u.inch)
        self.assertApproxEqual(0.785398 * u.inch**2, A, uncertainty=1e-5)
        A = ctb.geometry.circle_area(25.4 * u.mm)
        self.assertApproxEqual(506.707 * u.mm**2, A, uncertainty=1e-5)

    def test_cylinder_volume_numbers(self):
        """1 m bore and 1 m height hold 785.398 litres; mixed units work."""
        V = ctb.geometry.cylinder_volume(1 * u.m, 100 * u.cm)
        self.assertApproxEqual(785.398 * u.L, V, uncertainty=1e-5)
