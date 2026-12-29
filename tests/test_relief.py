"""Relief sizing: API 520 and CGA S-1.3."""

import unittest

import CryoToolBox as ctb
from tests.common import ApproxTestCase, ht, Q_, setUpModule, skip_RP_test, u


class ReliefTest(ApproxTestCase):
    """Relief sizing, checked against published examples"""

    @unittest.skipIf(
        skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests."
    )
    def test_API_subsonic(self):
        """Example from API 5.6"""
        m_dot = 53500 * u.lb / u.hr
        fluid = ht.ThermState("propane&butane", backend="REFPROP")
        fluid.set_mole_fractions(0.5, 0.5)
        fluid.update_kw(T=627 * u.degR, P=97.2 * u.psi)
        P_back = 77.2 * u.psi
        A_expect = 6.55 * u.inch**2
        A_calc = ht.A_relief_API(m_dot, fluid, P_back=P_back)
        self.assertApproxEqual(A_expect, A_calc, uncertainty=0.05)

    @unittest.skipIf(
        skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests."
    )
    def test_API_sonic(self):
        """Example from API 5.6"""
        m_dot = 53500 * u.lb / u.hr
        fluid = ht.ThermState("propane&butane", backend="REFPROP")
        fluid.set_mole_fractions(0.5, 0.5)
        fluid.update_kw(T=627 * u.degR, P=97.2 * u.psi)
        P_back = Q_(0, u.psig)
        A_expect = 5.73 * u.inch**2
        A_calc = ht.A_relief_API(m_dot, fluid, P_back=P_back)
        self.assertApproxEqual(A_expect, A_calc, uncertainty=0.05)

    def test_theta(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=1 * u.bar, Q=0.5)
        self.assertAlmostEqual(4.20982594 * u.K, ctb.cga.theta(fluid))
        # Supercritical test
        fluid.update_kw(P=20 * u.bar, T=10 * u.K)
        # The optimiser finds the temperature to about 1e-5 of its value.
        self.assertApproxEqual(11.9574303 * u.K, ctb.cga.theta(fluid), uncertainty=2e-5)

    def test_calculate_fluid_FR(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=0.9090909090909091 * u.bar, Q=0.5)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertAlmostEqual(4.20982594 * u.K, fluid_FR.T)
        # Supercritical test
        fluid.update_kw(P=18.18181818181818 * u.bar, T=10 * u.K)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertApproxEqual(11.9574303 * u.K, fluid_FR.T, uncertainty=2e-5)

    def test_G_i(self):
        test_fluid = ctb.ThermState("air", P=Q_(100, u.psig), Q=1)
        self.assertApproxEqual(10.2, ctb.cga.G_i(test_fluid), uncertainty=0.05)
        test_fluid = ctb.ThermState("hydrogen", P=100 * u.psi, Q=1)
        self.assertApproxEqual(8.272, ctb.cga.G_i(test_fluid), uncertainty=0.01)
        test_fluid = ctb.ThermState("hydrogen", P=200 * u.psi, T=ctb.T_NTP)
        T = ctb.cga.theta(test_fluid)
        test_fluid.update_kw(P=test_fluid.P, T=T)
        self.assertApproxEqual(13.52, ctb.cga.G_i(test_fluid), uncertainty=0.01)

    def test_G_u(self):
        test_fluid = ctb.ThermState("air", P=Q_(100, u.psig), Q=1)
        self.assertApproxEqual(59, ctb.cga.G_u(test_fluid), uncertainty=0.05)
        test_fluid = ctb.ThermState("air", P=Q_(200, u.psig), Q=1)
        self.assertApproxEqual(69, ctb.cga.G_u(test_fluid), uncertainty=0.05)

    def test_average_spec_heat(self):
        # CGA S-1.3 2008 Table 5
        table_5 = {
            "nitrogen": (2170 * u.kPa, 1.2167 * u.kJ / u.kg / u.K),
            "argon": (2170 * u.kPa, 0.6225 * u.kJ / u.kg / u.K),
            "hydrogen": (1067 * u.kPa, 13.3701 * u.kJ / u.kg / u.K),
            "neon": (2170 * u.kPa, 1.1245 * u.kJ / u.kg / u.K),
        }
        for gas, (P, Cp) in table_5.items():
            fluid = ctb.ThermState(gas, P=P, Q=1)
            Cp_calc = ctb.cga._average_spec_heat(fluid)
            self.assertApproxEqual(Cp, Cp_calc, 0.15)

    def test_calculate_inlet_temp(self):
        # Test of basic functionality
        fluid = ctb.ThermState("argon", P=2 * u.bar, Q=0)
        m_dot = 100 * u.g / u.s
        pipe = ctb.piping.Pipe(1, L=10 * u.m)
        ctb.cga.calculate_inlet_temp(fluid, m_dot, pipe, condition=None)


class ReliefFacadeTest(unittest.TestCase):
    def test_relief_exports_legacy_helpers(self):
        self.assertIs(ctb.relief.A_relief_API, ctb.A_relief_API)
        self.assertIs(ctb.relief.P_FR, ctb.cga.P_FR)
        self.assertIs(ctb.relief.G_nozzle, ctb.piping.G_nozzle)
