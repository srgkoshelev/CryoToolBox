"""Heat transfer, material properties and other general functions."""

import unittest

import CryoToolBox as ctb
from tests.common import ApproxTestCase, ht, Q_, setUpModule, u


class FunctionsTest(ApproxTestCase):
    """General functions"""

    def test_rad_hl_1(self):
        eps = 0.02
        T1 = Q_(27, u.degC)
        T2 = Q_(-183, u.degC)
        A = 0.05 * u.m**2
        heat_flow = abs(ht.rad_hl(T1, eps, T2, eps)) * A
        self.assertAlmostEqual(0.23054, heat_flow.to(u.W).magnitude, 5)

    def test_rad_hl_2(self):
        eps = 0.55
        T1 = Q_(27, u.degC)
        T2 = Q_(-183, u.degC)
        A = 0.05 * u.m**2
        heat_flow = abs(ht.rad_hl(T1, eps, T2, eps)) * A
        self.assertAlmostEqual(8.65727, heat_flow.to(u.W).magnitude, 5)

    def test_rad_hl_3(self):
        eps = 0.8
        T1 = Q_(327, u.degC)
        T2 = Q_(127, u.degC)
        eps_b = 0.05
        heat_flow = abs(ht.rad_hl(T1, eps, T2, eps, baffles={"N": 1, "eps": eps_b}))
        self.assertAlmostEqual(145.7373409, heat_flow.to(u.W / u.m**2).magnitude, 5)

    def test_rad_hl_4(self):
        T1 = Q_(327, u.degC)
        eps_1 = 0.8
        T2 = Q_(127, u.degC)
        eps_2 = 0.4
        eps_b = 0.05
        heat_flow = abs(ht.rad_hl(T1, eps_1, T2, eps_2, baffles={"N": 1, "eps": eps_b}))
        self.assertAlmostEqual(141.3739475, heat_flow.to(u.W / u.m**2).magnitude, 5)

    def test_mean_free_path(self):
        """Barron, Example 9.1"""
        fluid = ctb.ThermState("helium", T=290 * u.K, P=5 * u.mtorr)
        mfp_exp = 28.2 * u.mm
        self.assertApproxEqual(mfp_exp, ctb.mean_free_path(fluid), 0.01)

    def test_Kv_Cv(self):
        """
        Test conversion between flow coefficients Kv and Cv.

        Verifies that:
        - Cv_to_Kv conversion is accurate
        - Round-trip conversion (Cv_to_Kv and Kv_to_Cv) is accurate
        """
        Cv = 1
        self.assertApproxEqual(0.86, ctb.Cv_to_Kv(Cv), 0.86)
        self.assertApproxEqual(Cv, ctb.Kv_to_Cv(ctb.Cv_to_Kv(Cv)), Cv)

    def test_nist_property(self):
        T1 = 10 * u.K
        k = ctb.nist_property(ctb.Material.SS304, ctb.Property.TC, T1)
        self.assertAlmostEqual(k, 0.90385757 * u.W / u.m / u.K)
        # If two temperatures are the same, should give value for the temperature
        k = ctb.nist_property(ctb.Material.SS304, ctb.Property.TC, T1, T1)
        self.assertAlmostEqual(k, 0.90385757 * u.W / u.m / u.K)
        # Integral value from Barron, Cryogenic Heat Transfer Table 2.2
        k = ctb.nist_property(ctb.Material.SS304, ctb.Property.TC, 4 * u.K, T1)
        self.assertAlmostEqual(k, 3.5 / (T1 - 4 * u.K) * u.W / u.m, places=1)

    def test_nist_property_accepts_string_identifiers(self):
        expected = ctb.nist_property(ctb.Material.SS304, ctb.Property.TC,
                                     10 * u.K)
        self.assertEqual(ctb.nist_property('SS304', 'TC', 10 * u.K), expected)

    def test_nist_property_validates_both_interval_bounds(self):
        with self.assertRaises(ctb.NISTError):
            ctb.nist_property(ctb.Material.SS304, ctb.Property.TC,
                              4 * u.K, 301 * u.K)
        with self.assertRaises(ctb.NISTError):
            ctb.nist_property(ctb.Material.SS304, ctb.Property.LE, 0 * u.K)

    def test_nist_property_linear_expansion_interval(self):
        material = ctb.Material.SS304
        prop = ctb.Property.LE
        low = ctb.nist_property(material, prop, 4 * u.K)
        high = ctb.nist_property(material, prop, 300 * u.K)
        change = ctb.nist_property(material, prop, 4 * u.K, 300 * u.K)
        reverse = ctb.nist_property(material, prop, 300 * u.K, 4 * u.K)
        self.assertAlmostEqual(change, high-low)
        self.assertAlmostEqual(reverse, -change)

    def test_nist_property_piecewise_average(self):
        material = ctb.Material.SS316
        prop = ctb.Property.SH
        low_average = ctb.nist_property(material, prop, 40 * u.K, 50 * u.K)
        high_average = ctb.nist_property(material, prop, 50 * u.K, 60 * u.K)
        combined = ctb.nist_property(material, prop, 40 * u.K, 60 * u.K)
        self.assertAlmostEqual(
            ctb.nist_property(material, prop, 50 * u.K),
            100.2389711 * u.J/(u.kg*u.K),
        )
        self.assertAlmostEqual(combined, (low_average+high_average)/2)


class Nu_test(ApproxTestCase):
    def test_Nu_vplate(self):
        fluid = ht.AIR
        Pr = fluid.Prandtl
        # Estimated values from Figure 4.7 of Handbook of Heat Transfer
        figure_4_7_HHT = [(100, 2.5), (1e5, 10), (1e6, 17), (1e10, 200)]
        for Ra, Nu in figure_4_7_HHT:
            self.assertApproxEqual(Nu, ht.Nu_vplate(Pr, Ra), 0.1)

    def test_C_t_bar_cyl(self):
        self.assertApproxEqual(0.103, ht.C_t_bar_cyl(0.71), uncertainty=1e-5)
        self.assertApproxEqual(
            (0.103 + 0.109) / 2, ht.C_t_bar_cyl((0.71 + 6) / 2), uncertainty=1e-5
        )

    def test_Nu_hcyl(self):
        Pr = 0.71  # Taken as Pr for air
        figure_4_17_HHT = [(1, 1), (1e-6, 0.3), (1e-9, 0.2), (1e5, 8)]
        for Ra, Nu in figure_4_17_HHT:
            self.assertApproxEqual(Nu, ht.Nu_hcyl(Pr, Ra), 0.1)

    def test_Nu_vcyl(self):
        Pr = 0.7
        Ra = 1e6
        thesis_data = {
            10: [
                (1e6, 23),
                (1e4, 11),
                # (1e3, 8.5),
                # (1e2, 7),
                (1e7, 38),
                (1e8, 60),
                (1e9, 100),
            ],
            5: [
                (1e4, 8.2),
                # (1e5, 10.3),
                (1e6, 20),
                (1e7, 35),
                (1e8, 60),
            ],
            1: [
                (1e4, 6),
                (1e5, 10),
                # (1e6, 10.8),
                (1e7, 30),
            ],
            0.1: [
                # (1e2, 1.3),
                # (1e3, 2.6),
                (1e4, 5)
            ],
        }
        for AR, plot_data in thesis_data.items():
            for Ra, Nu in plot_data:
                D = 1 * u.inch
                L = D * AR
                self.assertApproxEqual(Nu, ht.Nu_vcyl(Pr, Ra, D, L), uncertainty=0.4)
