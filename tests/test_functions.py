"""Heat transfer, material properties and other general functions."""

import logging
import math
import unittest
from types import SimpleNamespace

import CoolProp.CoolProp as CP
from CoolProp.CoolProp import PropsSI
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import j0, j1, jn_zeros

import CryoToolBox as ctb
from tests.common import (
    ApproxTestCase,
    ht,
    known_defect,
    Q_,
    setUpModule,
    u,
)

W_mK = u.W / (u.m * u.K)
J_kgK = u.J / (u.kg * u.K)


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

    def test_rad_hl_area_ratio(self):
        """Long concentric cylinders, inner one cold (Incropera, Table 13.3).

        Q = sigma*A_c*(T_h**4-T_c**4) / (1/eps_c + A_c/A_h*(1/eps_h-1)). With
        F1_2 = A_c/A_h the function gives the flux per area of the hot surface.
        """
        A_c, A_h = 0.5 * u.m**2, 2 * u.m**2
        eps_c, eps_h = 0.1, 0.3
        resistance = 1 / eps_c + 0.25 * (1 / eps_h - 1)
        sigma = 5.670374e-8 * u.W / (u.m**2 * u.K**4)
        heat = sigma * A_c * ((300 * u.K) ** 4 - (80 * u.K) ** 4) / resistance
        flux = ht.rad_hl(80 * u.K, eps_c, 300 * u.K, eps_h, F1_2=0.25)
        self.assertApproxEqual(heat.to(u.W), flux * A_h, uncertainty=1e-5)

    def test_rad_hl_baffles(self):
        """N shields with the emissivity of the walls divide the load by N+1."""
        eps = 0.05
        bare = ht.rad_hl(80 * u.K, eps, 300 * u.K, eps)
        for N in (1, 4):
            shielded = ht.rad_hl(
                80 * u.K, eps, 300 * u.K, eps, baffles={"N": N, "eps": eps}
            )
            self.assertApproxEqual(bare / (N + 1), shielded, uncertainty=1e-9)

    @known_defect("REL-29")
    def test_rad_hl_keeps_arguments(self):
        """The caller's temperatures keep their units."""
        T_hot = Q_(27, u.degC)
        ht.rad_hl(80 * u.K, 0.1, T_hot, 0.1)
        self.assertEqual(u.degC, T_hot.units)

    def test_conduction_1D(self):
        """q = k*A*dT/L: 15 W/(m*K) * 1 cm2 * 10 K / 0.5 m = 30 mW."""
        for dT in (10 * u.K, Q_(27, u.degC) - Q_(17, u.degC), Q_(10, u.delta_degC)):
            q = ctb.conduction_1D(1 * u.cm**2, 0.5 * u.m, 15 * W_mK, dT)
            self.assertApproxEqual(0.03 * u.W, q, uncertainty=1e-6)

    @known_defect("REL-17")
    def test_conduction_1D_degC(self):
        """A difference typed as 10 degC is refused or taken as 10 K."""
        try:
            q = ctb.conduction_1D(1 * u.cm**2, 0.5 * u.m, 15 * W_mK, Q_(10, u.degC))
        except (TypeError, ValueError):
            return
        self.assertApproxEqual(0.03 * u.W, q, uncertainty=1e-6)

    def test_conduction_cyl(self):
        """q = 2*pi*L*k*dT/ln(Do/Di), and a thin wall acts as a flat plate."""
        L, k, dT = 2 * u.m, 0.5 * W_mK, 10 * u.K
        D_i = 100 * u.mm
        q = ctb.conduction_cyl(D_i, math.e * D_i, L, k, dT)
        self.assertApproxEqual(20 * math.pi * u.W, q, uncertainty=1e-6)
        wall = 0.1 * u.mm
        q_thin = ctb.conduction_cyl(D_i, D_i + 2 * wall, L, k, dT)
        q_flat = k * math.pi * (D_i + wall) * L * dT / wall
        self.assertApproxEqual(q_flat.to(u.W), q_thin, uncertainty=1e-4)

    def test_mean_free_path(self):
        """Barron, Example 9.1"""
        fluid = ctb.ThermState("helium", T=290 * u.K, P=5 * u.mtorr)
        mfp_exp = 28.2 * u.mm
        self.assertApproxEqual(mfp_exp, ctb.mean_free_path(fluid), 0.01)

    def test_Kn(self):
        """Barron, Example 9.1: a path of 28.2 mm in a gap of 10 mm."""
        fluid = ctb.ThermState("helium", T=290 * u.K, P=5 * u.mtorr)
        self.assertApproxEqual(2.82, float(ctb.Kn(fluid, 10 * u.mm)), 0.01)

    @known_defect("REL-26")
    def test_Kn_units(self):
        """The number shown is the Knudsen number, without hidden units."""
        fluid = ctb.ThermState("helium", T=290 * u.K, P=5 * u.mtorr)
        Kn = ctb.Kn(fluid, 10 * u.mm)
        self.assertApproxEqual(2.82, getattr(Kn, "magnitude", Kn), 0.01)

    def test_Kv_Cv(self):
        """
        Test conversion between flow coefficients Kv and Cv.

        Verifies that:
        - Cv_to_Kv conversion is accurate
        - Round-trip conversion (Cv_to_Kv and Kv_to_Cv) is accurate

        IEC 60534: Kv = 0.865*Cv and Cv = 1.156*Kv. By definition, 1 US gal/min
        is 0.2271247 m3/h and 1 bar is 14.50377 psi:
        0.2271247 * 14.50377**0.5 = 0.864978.
        """
        self.assertApproxEqual(0.865, ctb.Cv_to_Kv(1), 1e-3)
        self.assertApproxEqual(1.156, ctb.Kv_to_Cv(1), 1e-3)
        self.assertApproxEqual(0.2271247 * 14.50377**0.5, ctb.Cv_to_Kv(1), 1e-6)
        Cv = 12.5
        self.assertApproxEqual(Cv, ctb.Kv_to_Cv(ctb.Cv_to_Kv(Cv)), 1e-9)

    def test_stored_energy(self):
        """Warm gas at low pressure against isentropic expansion to 1 atm.

        E = m*(u1 - u2) with s2 = s1, from CoolProp. The ideal-gas formula holds
        within 0.5 % here; dense gas and liquid are REL-5 and REL-6.
        """
        P_out = ctb.P_NTP.m_as(u.Pa)
        for name in ("nitrogen", "helium"):
            for P in (3e5, 5e5):
                with self.subTest(fluid=name, P=P):
                    rho = PropsSI("Dmass", "P", P, "T", 300, name)
                    s = PropsSI("Smass", "P", P, "T", 300, name)
                    u1 = PropsSI("Umass", "P", P, "T", 300, name)
                    u2 = PropsSI("Umass", "P", P_out, "Smass", s, name)
                    fluid = ctb.ThermState(name, P=P * u.Pa, T=300 * u.K)
                    E = ctb.stored_energy(fluid, 2 * u.m**3)
                    self.assertApproxEqual(2 * rho * (u1 - u2) * u.J, E, 0.01)

    @known_defect("REL-4")
    def test_blast_radius(self):
        """All distances are lengths and double with 8 times the energy.

        Cube-root scaling (Hopkinson-Cranz), the same for any source (D9).
        """
        near = ctb.blast_radius(1 * u.GJ)
        far = ctb.blast_radius(8 * u.GJ)
        self.assertGreater(len(near), 0)
        for D_near, D_far in zip(near, far, strict=True):
            self.assertGreater(D_near, 0 * u.m)
            self.assertApproxEqual(2, (D_far / D_near).m_as(""), 1e-6)

    def test_TNT_energy(self):
        """A ton of TNT is 4.184 GJ by convention; PCC-2 takes 2 % more."""
        self.assertApproxEqual(4184 * u.kJ / u.kg, ctb.functions.E_TNT, 0.03)

    @known_defect("REL-23")
    def test_theta_heat(self):
        """The deprecated wrapper returns what cga.theta() returns."""
        logging.disable(logging.WARNING)
        self.addCleanup(logging.disable, logging.NOTSET)
        fluid = ctb.ThermState("helium", P=1 * u.bar, Q=0.5)
        self.assertApproxEqual(ctb.cga.theta(fluid), ctb.theta_heat(fluid), 2e-5)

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
        # The line above allows 9 %; the table value has two digits.
        self.assertApproxEqual(3.5 * u.W / u.m, k * (T1 - 4 * u.K), 0.02)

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

    def test_nist_property_unknown(self):
        """Missing data are refused, never replaced."""
        for args in (("G10", "LE"), ("SS316", "EC"), ("brass", "TC")):
            with self.subTest(args=args), self.assertRaises(ctb.NISTError):
                ctb.nist_property(*args, 100 * u.K)
        with self.assertRaises(ctb.NISTError):
            ctb.nist_property("OFHC", "TC", 100 * u.K, RRR_OFHC=75)

    def test_nist_property_default_RRR(self):
        """Copper without RRR uses RRR = 100 and says so."""
        with self.assertLogs("CryoToolBox", "WARNING"):
            k = ctb.nist_property("OFHC", "TC", 20 * u.K)
        expected = ctb.nist_property("OFHC", "TC", 20 * u.K, RRR_OFHC=100)
        self.assertApproxEqual(expected, k, 1e-9)

    def test_nist_average_needs_full_coverage(self):
        """An average over a range that the equations do not cover is refused."""

        def constant(T, coefs):
            return coefs[0]

        fits = ({"range": (4, 20), "coefs": [1]}, {"range": (30, 50), "coefs": [3]})
        average = ctb.functions._nist_quad
        self.assertApproxEqual(1, average(5, 20, constant, fits), 1e-6)
        for T_1, T_2 in ((5, 40), (40, 60)):
            with self.subTest(T_1=T_1, T_2=T_2), self.assertRaises(ctb.NISTError):
                average(T_1, T_2, constant, fits)

    def test_nist_values_over_range(self):
        """Every table is positive and smooth in steps of 1 K over its range.

        A wrong coefficient makes the fits jump by orders of magnitude. Nothing
        real grows faster than T**4 here: a factor of 2.5 from 4 K to 5 K.
        """
        for material, properties in ctb.functions._NIST_DATA.items():
            for prop, data in properties.items():
                if prop == ctb.Property.LE:
                    continue
                ranges = [fit["range"] for fit in data.get("fits", (data,))]
                low, high = min(r[0] for r in ranges), max(r[1] for r in ranges)
                with self.subTest(material=material, prop=prop):
                    values = [
                        ctb.nist_property(material, prop, T * u.K, RRR_OFHC=100).m
                        for T in range(max(low, 4), high + 1)
                    ]
                    self.assertGreater(min(values), 0)
                    for v_1, v_2 in zip(values, values[1:]):
                        self.assertTrue(1 / 2.5 < v_2 / v_1 < 2.5)


class NISTDataTest(ApproxTestCase):
    """NIST curve fits against data from other sources"""

    def _check(self, prop, unit, tables, uncertainty):
        for material, table in tables.items():
            for T, value in table.items():
                with self.subTest(material=material, T=T):
                    calc = ctb.nist_property(material, prop, T * u.K, RRR_OFHC=100)
                    self.assertApproxEqual(value * unit, calc, uncertainty)

    def test_conductivity(self):
        """Handbook conductivities.

        304 steel from 100 K: Incropera, Table A.1. Others: rounded values as
        listed in Ekin, Experimental Techniques for Low-Temperature Measurements.
        These agree with NIST to about three digits and are probably NIST data
        too: they find a wrong coefficient here, not an error of NIST. NIST has
        one curve for 304 and 316. G10 is normal to the cloth (REL-18).
        """
        steel = {20: 2.17, 100: 9.2, 200: 12.6, 300: 14.9}
        tables = {
            "SS304": steel,
            "SS316": steel,
            "AL6061": {4: 5.35, 20: 28.4, 77: 83.6, 295: 155},
            "G10": {20: 0.16, 77: 0.28, 295: 0.60},
            "PTFE": {20: 0.14, 77: 0.23, 295: 0.27},
        }
        self._check("TC", W_mK, tables, 0.04)

    def test_copper_conductivity_4K(self):
        """Wiedemann-Franz law at 4 K: k = L0*T/rho, rho = rho(273 K)/RRR.

        L0 = 2.443e-8 W*ohm/K2, rho(273 K) = 1.543e-8 ohm*m for copper.
        """
        for RRR in (50, 100, 150, 300, 500):
            with self.subTest(RRR=RRR):
                expected = 2.443e-8 * 4 * RRR / 1.543e-8 * W_mK
                k = ctb.nist_property("OFHC", "TC", 4 * u.K, RRR_OFHC=RRR)
                self.assertApproxEqual(expected, k, 0.03)

    def test_copper_conductivity_300K(self):
        """Incropera, Table A.1: 401 W/(m*K), nearly the same for any RRR."""
        for RRR in (50, 100, 150, 300, 500):
            with self.subTest(RRR=RRR):
                k = ctb.nist_property("OFHC", "TC", 300 * u.K, RRR_OFHC=RRR)
                self.assertApproxEqual(401 * W_mK, k, 0.03)

    def test_specific_heat(self):
        """Handbook heat capacities.

        Metals: Incropera, Table A.1; pure aluminum stands for 6061, and 304 for
        316 below 300 K. PTFE and G10: about 1 kJ/(kg*K) at room temperature,
        data sheets.
        """
        tables = {
            "SS304": {100: 272, 200: 402, 300: 477},
            "SS316": {100: 272, 200: 402, 300: 468},
            "AL6061": {100: 482, 200: 798, 300: 903},
            "OFHC": {100: 252, 200: 356, 300: 385},
            "PTFE": {295: 1000},
            "G10": {295: 1000},
        }
        self._check("SH", J_kgK, tables, 0.07)

    def test_copper_specific_heat_10K(self):
        """Electrons and Debye lattice: gamma*T + 12*pi**4/5*R*(T/theta)**3.

        Copper: gamma = 0.695 mJ/(mol*K2), theta = 344 K, 63.546 g/mol.
        """
        lattice = 12 * math.pi**4 / 5 * 8.314463 * (10 / 344) ** 3
        expected = (0.695e-3 * 10 + lattice) / 0.063546 * J_kgK
        c = ctb.nist_property("OFHC", "SH", 10 * u.K)
        self.assertApproxEqual(expected, c, 0.03)

    def test_contraction(self):
        """Total contraction from 293 K in percent, as listed in Ekin."""
        tables = {
            "SS304": {4: 0.30, 77: 0.28},
            "AL6061": {4: 0.414, 77: 0.389},
            "PTFE": {4: 2.14, 77: 1.94},
        }
        for material, table in tables.items():
            for T, value in table.items():
                with self.subTest(material=material, T=T):
                    change = ctb.nist_property(material, "LE", T * u.K, 293 * u.K)
                    self.assertApproxEqual(value, change.m_as("") * 100, 0.02)

    def test_contraction_plateau(self):
        """Constant below 23 K (304) and 18 K (6061), and no jump to the fit.

        The expansion coefficient of both is below 3e-6 1/K up to 35 K.
        """
        for material, T_low in (("SS304", 23), ("AL6061", 18)):
            with self.subTest(material=material):
                change = [
                    ctb.nist_property(material, "LE", T * u.K).m_as("")
                    for T in range(4, 36)
                ]
                self.assertEqual(1, len(set(change[: T_low - 4])))
                for low, high in zip(change, change[1:]):
                    self.assertLess(abs(high - low), 3e-6)

    def test_expansion_reference(self):
        """NIST gives the length change from 293 K, so it is zero there.

        The PTFE fit is 0.004 % off at 293 K, the metals less than 0.0002 %.
        """
        for material, limit in (("SS304", 2e-6), ("AL6061", 2e-6), ("PTFE", 5e-5)):
            with self.subTest(material=material):
                change = ctb.nist_property(material, "LE", 293 * u.K)
                self.assertAlmostEqual(0, change.m_as(""), delta=limit)

    def test_copper_expansion(self):
        """Copper: 16.7e-6 1/K at 293 K; 0.324 % contraction to 4 K."""
        alpha = ctb.nist_property("OFHC", "EC", 293 * u.K)
        self.assertApproxEqual(16.7e-6 / u.K, alpha, 0.02)
        average = ctb.nist_property("OFHC", "EC", 4 * u.K, 293 * u.K)
        self.assertApproxEqual(0.324e-2, (average * 289 * u.K).m_as(""), 0.02)


class DimensionlessTest(ApproxTestCase):
    """Dimensionless numbers and transient conduction"""

    def setUp(self):
        self.air = ctb.ThermState("air", P=1 * u.atm, T=300 * u.K)

    def test_Re(self):
        """Pipe flow: Re = 4*m/(pi*D*mu); water at 300 K, 855e-6 Pa*s."""
        water = ctb.ThermState("water", P=1 * u.atm, T=300 * u.K)
        D = 1 * u.cm
        Re = ctb.Re(water, 0.1 * u.kg / u.s, D, math.pi * D**2 / 4)
        self.assertApproxEqual(4 * 0.1 / (math.pi * 0.01 * 855e-6), Re, 0.01)

    def test_Gr_Ra_Pr(self):
        """Air at 300 K, 1 atm, Incropera, Table A.4; plate of 0.5 m, 10 K.

        nu = 15.89e-6 m2/s, alpha = 22.5e-6 m2/s, Pr = 0.707, beta = 1/T.
        """
        nu, alpha = 15.89e-6, 22.5e-6
        buoyancy = 9.80665 / 300 * 10 * 0.5**3
        for T_surf in (310 * u.K, 290 * u.K, Q_(36.85, u.degC)):
            Gr = ctb.Gr(self.air, T_surf, 0.5 * u.m)
            self.assertApproxEqual(buoyancy / nu**2, Gr, 0.03)
            Ra = ctb.Ra(self.air, T_surf, 0.5 * u.m)
            self.assertApproxEqual(buoyancy / (nu * alpha), Ra, 0.03)
        self.assertApproxEqual(0.707, float(ctb.Pr(self.air)), 0.01)

    def test_heat_trans_coef(self):
        """h = Nu*k/L; air at 300 K: k = 26.3e-3 W/(m*K), Incropera."""
        h = ctb.heat_trans_coef(self.air, 10, 10 * u.cm)
        self.assertApproxEqual(2.63 * u.W / (u.m**2 * u.K), h, 0.01)

    def test_Bi(self):
        """Bi = h*L/k = 10 * 0.005 / 15, also with the length in inches."""
        h = 10 * u.W / (u.m**2 * u.K)
        for L in (5 * u.mm, 5 / 25.4 * u.inch):
            Bi = ctb.Bi(15 * W_mK, L, h)
            self.assertApproxEqual(10 * 0.005 / 15, Bi.m_as(""), 1e-6)

    def test_alpha(self):
        """AISI 304 at 300 K: 3.95e-6 m2/s, Incropera, Table A.1."""
        alpha = ctb.alpha(14.9 * W_mK, 7900 * u.kg / u.m**3, 477 * J_kgK)
        self.assertApproxEqual(3.95e-6 * u.m**2 / u.s, alpha, 0.002)

    def test_theta_temp(self):
        """A quarter of the initial difference is left, in any unit."""
        T_i, T_inf = 300 * u.K, 80 * u.K
        for T in (135 * u.K, Q_(135 - 273.15, u.degC), 243 * u.degR):
            theta = ctb.theta_temp(T, T_i, T_inf)
            self.assertApproxEqual(0.25, theta.m_as(""), 1e-6)

    @staticmethod
    def _cylinder_term(Bi, n=1):
        """Exact zeta_n and C_n of the infinite cylinder, Bi = h*r0/k.

        Incropera, eq. 5.50: zeta*J1(zeta) = Bi*J0(zeta),
        C = 2/zeta * J1(zeta)/(J0(zeta)**2 + J1(zeta)**2).
        """
        low = 1e-9 if n == 1 else jn_zeros(1, n)[n - 2]
        high = jn_zeros(0, n)[-1]
        zeta = brentq(lambda z: z * j1(z) - Bi * j0(z), low, high)
        return zeta, 2 / zeta * j1(zeta) / (j0(zeta) ** 2 + j1(zeta) ** 2)

    def test_cylinder_coefficients(self):
        """zeta1 and C1 against the exact roots at all points of the table.

        The table entry for Bi = 0.3 is 0.12 % low: 0.7456, exact 0.7465.
        """
        for Bi in ctb.functions._Bi_data:
            with self.subTest(Bi=Bi):
                zeta, C = self._cylinder_term(Bi)
                uncertainty = 2e-3 if Bi == 0.3 else 5e-4
                self.assertApproxEqual(zeta, float(ctb.zeta1_cyl(Bi)), uncertainty)
                self.assertApproxEqual(C, float(ctb.C1_cyl(Bi)), 1e-4)

    def test_cylinder_coefficients_large_Bi(self):
        """Fixed surface temperature: the first zero of J0, 2.4048."""
        zeta, C = self._cylinder_term(1e6)
        self.assertApproxEqual(2.4048, zeta, 1e-4)
        self.assertApproxEqual(zeta, ctb.zeta1_cyl(1e6), 5e-4)
        self.assertApproxEqual(C, ctb.C1_cyl(1e6), 5e-4)

    def test_Fo_cyl(self):
        """Time from the center temperature given by four terms of the series.

        The function keeps one term, which is enough within 1 % for Fo >= 0.3.
        """
        for Bi in (1, 10):
            for Fo in (0.3, 1):
                with self.subTest(Bi=Bi, Fo=Fo):
                    terms = [self._cylinder_term(Bi, n) for n in (1, 2, 3, 4)]
                    theta = sum(C * math.exp(-(z**2) * Fo) for z, C in terms)
                    Fo_calc = ctb.Fo_cyl(theta, Bi)
                    self.assertApproxEqual(Fo, Fo_calc.m_as(""), 0.01)


class TwoPhaseViscosityTest(ApproxTestCase):
    """Mixture viscosity for the friction of two-phase flow"""

    models = ("cicchitti", "mcadams", "dukler")

    def boiling(self, name="nitrogen", **kwargs):
        return ctb.ThermState(name, P=1.2 * u.bar, **kwargs)

    def test_published_examples(self):
        """Examples in the documentation of the library fluids, two-phase flow.

        x = 0.4, liquid 1e-3 Pa*s and 850 kg/m3, gas 1e-5 Pa*s and 1.2 kg/m3.
        The molar quality differs, as in a mixture; the formulas are per mass.
        """
        liquid = {CP.iviscosity: 1e-3, CP.iDmass: 850}
        gas = {CP.iviscosity: 1e-5, CP.iDmass: 1.2}
        state = SimpleNamespace(
            Q=0.7,
            Qmass=0.4,
            _AbstractState=SimpleNamespace(
                saturated_liquid_keyed_output=liquid.__getitem__,
                saturated_vapor_keyed_output=gas.__getitem__,
            ),
        )
        for model, expected in (
            ("cicchitti", 0.000604),
            ("mcadams", 2.4630541871921184e-05),
            ("dukler", 1.2092040385066917e-05),
        ):
            with self.subTest(model=model):
                mu = ctb.two_phase_viscosity(state, model=model)
                self.assertApproxEqual(expected * u.Pa * u.s, mu, 1e-9)

    def test_fluids(self):
        """The formulas with CoolProp's saturated liquid and vapor."""
        x = 0.3
        for name in ("helium", "hydrogen", "nitrogen", "argon", "oxygen"):
            mu_l, mu_g, rho_l, rho_g = (
                PropsSI(output, "P", 1.2e5, "Q", Q, name)
                for output in ("viscosity", "Dmass")
                for Q in (0, 1)
            )
            rho = 1 / (x / rho_g + (1 - x) / rho_l)
            for model, expected in (
                ("cicchitti", x * mu_g + (1 - x) * mu_l),
                ("mcadams", mu_l * mu_g / (x * mu_l + (1 - x) * mu_g)),
                ("dukler", rho * (x * mu_g / rho_g + (1 - x) * mu_l / rho_l)),
            ):
                with self.subTest(name=name, model=model):
                    mu = ctb.two_phase_viscosity(self.boiling(name, Q=x), model)
                    self.assertApproxEqual(expected * u.Pa * u.s, mu, 1e-6)

    def test_default(self):
        """Cicchitti, decision D18."""
        fluid = self.boiling(Q=0.3)
        self.assertEqual(
            ctb.two_phase_viscosity(fluid, model="cicchitti"),
            ctb.two_phase_viscosity(fluid),
        )

    def test_saturated_liquid_and_vapor(self):
        """The ends of the range must give the viscosity of the single phase."""
        for Q in (0, 1):
            expected = PropsSI("viscosity", "P", 1.2e5, "Q", Q, "nitrogen")
            for model in self.models:
                with self.subTest(Q=Q, model=model):
                    mu = ctb.two_phase_viscosity(self.boiling(Q=Q), model)
                    self.assertApproxEqual(expected * u.Pa * u.s, mu, 1e-9)

    def test_rounding_at_saturation(self):
        """Saturated states set by enthalpy may have Q = -5e-12 or 1 + 5e-12."""
        for Q in (0, 1):
            expected = PropsSI("viscosity", "P", 1.2e5, "Q", Q, "nitrogen")
            H = self.boiling(Q=Q).Hmass
            for dH in (-1e-6, 1e-6):
                fluid = self.boiling(Hmass=H + dH * u.J / u.kg)
                for model in self.models:
                    with self.subTest(Q=fluid.Q, model=model):
                        mu = ctb.two_phase_viscosity(fluid, model)
                        self.assertApproxEqual(expected * u.Pa * u.s, mu, 1e-6)

    def test_ends_without_saturated_outputs(self):
        """The viscosity of the state itself is right at both ends.

        REFPROP has no saturated outputs if Q is outside of the range by
        rounding. HEPROP can report Q = 0 or 1 away from saturation.
        """
        mu = 2e-5 * u.Pa * u.s
        for Q in (-1e-12, 0, 1, 1 + 1e-12):
            with self.subTest(Q=Q):
                fluid = SimpleNamespace(Q=Q, viscosity=mu)
                self.assertEqual(mu, ctb.two_phase_viscosity(fluid))

    def test_single_phase(self):
        """Liquid, gas, supercritical and undefined states are refused."""
        for fluid in (
            self.boiling(T=70 * u.K),
            self.boiling(T=300 * u.K),
            ctb.ThermState("nitrogen", P=40 * u.bar, T=130 * u.K),
            ctb.ThermState("nitrogen"),
            # REFPROP gives such values for slightly subcooled liquid or
            # superheated gas.
            SimpleNamespace(Q=-1e-6),
            SimpleNamespace(Q=1 + 1e-6),
        ):
            with self.subTest(Q=fluid.Q):
                with self.assertRaisesRegex(ValueError, "fluid.viscosity"):
                    ctb.two_phase_viscosity(fluid)

    def test_unknown_model(self):
        """The message must list the formulas, also at the ends of the range."""
        for Q in (0, 0.3):
            with self.assertRaisesRegex(ValueError, "cicchitti.*mcadams.*dukler"):
                ctb.two_phase_viscosity(self.boiling(Q=Q), model="unknown")

    def test_state_is_kept(self):
        fluid = self.boiling(Q=0.3)
        before = fluid.Q, fluid.P, fluid.T, fluid.Dmass, fluid.Hmass
        ctb.two_phase_viscosity(fluid)
        self.assertEqual(before, (fluid.Q, fluid.P, fluid.T, fluid.Dmass, fluid.Hmass))


class Nu_test(ApproxTestCase):
    def test_C_l(self):
        """Exact boundary-layer solution for a vertical plate, Incropera 9.20.

        Nu = 4/3*g(Pr)*(Gr/4)**0.25 with
        g = 0.75*Pr**0.5/(0.609 + 1.221*Pr**0.5 + 1.238*Pr)**0.25.
        """
        for Pr in (0.1, 0.71, 6, 100):
            with self.subTest(Pr=Pr):
                g = 0.75 * Pr**0.5 / (0.609 + 1.221 * Pr**0.5 + 1.238 * Pr) ** 0.25
                C_l = 4 / 3 * g / (4 * Pr) ** 0.25
                self.assertApproxEqual(C_l, ctb.C_l(Pr), 0.02)

    def test_Nu_vplate_correlation(self):
        """Laminar range against Churchill and Chu, Incropera, eq. 9.26."""
        for Pr in (0.71, 6):
            for Ra in (1, 1e2, 1e4, 1e6):
                with self.subTest(Pr=Pr, Ra=Ra):
                    psi = (1 + (0.492 / Pr) ** (9 / 16)) ** (8 / 27)
                    Nu = (0.825 + 0.387 * Ra ** (1 / 6) / psi) ** 2
                    self.assertApproxEqual(Nu, ctb.Nu_vplate(Pr, Ra), 0.15)

    def test_Nu_vplate_turbulent(self):
        """Turbulent air against Churchill and Chu, Incropera, eq. 9.26."""
        Pr, Ra = 0.71, 1e13
        psi = (1 + (0.492 / Pr) ** (9 / 16)) ** (8 / 27)
        Nu = (0.825 + 0.387 * Ra ** (1 / 6) / psi) ** 2
        self.assertApproxEqual(Nu, ctb.Nu_vplate(Pr, Ra), 0.08)

    def test_Nu_t_vplate(self):
        """Handbook of Heat Transfer, eq. 4.24 and 4.33c, calculated separately.

        The equations are the ones in the package, not checked against the book,
        so this finds accidental changes only. At Ra = 1.4e9*Pr the turbulent
        part has half of its full value.
        """
        for Pr, C_t in ((6, 0.1125), (100, 0.0905)):
            self.assertApproxEqual(C_t, ctb.C_t_V(Pr), 1e-3)
        Ra = 1.4e9 * 6
        Nu = 0.1125 * Ra ** (1 / 3) / 2
        self.assertApproxEqual(Nu, ctb.Nu_t_vplate(6, Ra), 1e-3)

    def test_Nu_blend(self):
        """Laminar and turbulent parts add with power m: 2**(1/m) if equal.

        Handbook of Heat Transfer: m = 6 for the vertical plate (4.33d) and
        m = 10 for the horizontal cylinder (4.45d). Powers as in the package,
        not checked against the book.
        """
        self.assertApproxEqual(5 * 2 ** (1 / 6), ctb.Nu_blend(5, 5, 6), 1e-6)
        Pr = 0.71
        for Ra in (1e7, 1e8, 1e9):
            with self.subTest(Ra=Ra):
                parts = ctb.Nu_l_vplate(Pr, Ra), ctb.Nu_t_vplate(Pr, Ra)
                Nu = sum(part**6 for part in parts) ** (1 / 6)
                self.assertApproxEqual(Nu, ctb.Nu_vplate(Pr, Ra), 1e-6)
                parts = ctb.Nu_l_hcyl(Pr, Ra), ctb.Nu_t_hcyl(Ra, 0.103)
                Nu = sum(part**10 for part in parts) ** (1 / 10)
                self.assertApproxEqual(Nu, ctb.Nu_hcyl(Pr, Ra), 1e-6)

    def test_Nu_T_hcyl(self):
        """Laminar boundary layer around a horizontal cylinder, 0.772*C_l.

        The local layer grows with sin(phi)**(1/3) along the surface. The mean:
        (2/pi)**0.25 * (integral of sin(phi)**(1/3) from 0 to pi / pi)**0.75.
        """
        integral = quad(lambda phi: math.sin(phi) ** (1 / 3), 0, math.pi)[0]
        factor = (2 / math.pi) ** 0.25 * (integral / math.pi) ** 0.75
        ratio = ctb.Nu_T_hcyl(0.71, 1e5) / ctb.Nu_T_vplate(0.71, 1e5)
        self.assertApproxEqual(factor, ratio, 1e-3)

    def test_Nu_hcyl_correlation(self):
        """Air against Churchill and Chu, Incropera, eq. 9.34."""
        for Ra in (1e-3, 1, 1e3, 1e6, 1e9, 1e12):
            with self.subTest(Ra=Ra):
                psi = (1 + (0.559 / 0.71) ** (9 / 16)) ** (8 / 27)
                Nu = (0.60 + 0.387 * Ra ** (1 / 6) / psi) ** 2
                self.assertApproxEqual(Nu, ctb.Nu_hcyl(0.71, Ra), 0.2)

    @known_defect("REL-7")
    def test_Nu_hcyl_helium(self):
        """Helium gas, Pr = 0.66, against Churchill and Chu as for air."""
        for Ra in (1e5, 1e10):
            psi = (1 + (0.559 / 0.66) ** (9 / 16)) ** (8 / 27)
            Nu = (0.60 + 0.387 * Ra ** (1 / 6) / psi) ** 2
            self.assertApproxEqual(Nu, ctb.Nu_hcyl(0.66, Ra), 0.2)

    def test_Nu_l_vcyl(self):
        """Sparrow and Gregg: 5 % above the plate at D/L = 35/Gr**0.25, Pr = 0.72.

        This is the limit for using the plate formula, Incropera, section 9.6.
        """
        Pr, Gr = 0.72, 1e8
        D = 35 / Gr**0.25 * u.m
        Nu = float(ctb.Nu_l_vcyl(Pr, Gr * Pr, D, 1 * u.m))
        ratio = Nu / ctb.Nu_l_vplate(Pr, Gr * Pr)
        self.assertAlmostEqual(1.05, ratio, delta=0.01)

    def test_Nu_vcyl_large_diameter(self):
        """A vertical cylinder much wider than high acts as a flat plate."""
        for Ra in (1e4, 1e7, 1e10):
            with self.subTest(Ra=Ra):
                Nu = ctb.Nu_vcyl(0.71, Ra, 1000 * u.m, 1 * u.m)
                self.assertApproxEqual(ctb.Nu_vplate(0.71, Ra), Nu, 1e-3)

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
                # Read from a plot; the points in use agree within 29 %.
                self.assertApproxEqual(Nu, ht.Nu_vcyl(Pr, Ra, D, L), uncertainty=0.3)
