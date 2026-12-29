"""Conversion between mass flow and standard flow."""

import unittest

import CryoToolBox as ctb
from tests.common import ApproxTestCase, known_defect, setUpModule, u


class FlowTest(ApproxTestCase):
    """Flow conversion"""

    def test_to_standard_flow(self):
        self.assertRaises(ValueError, ctb.to_standard_flow, 1 * u.inch, ctb.AIR)

    def test_standard_flow_from_mass(self):
        """Nitrogen at 68 degF and 1 atm weighs 0.0727 lb/ft3 (1.165 kg/m3)."""
        fluid = ctb.ThermState("nitrogen", P=10 * u.bar, T=100 * u.K)
        q_std = ctb.to_standard_flow(7.27 * u.lb / u.min, fluid)
        self.assertApproxEqual(100 * u.ft**3 / u.min, q_std, uncertainty=2e-3)
        m_dot = ctb.to_mass_flow(100 * u.ft**3 / u.min, fluid)
        self.assertApproxEqual(7.27 * u.lb / u.min, m_dot, uncertainty=2e-3)

    def test_standard_flow_from_volume(self):
        """Actual to standard volume by the ideal-gas law, P/T ratio."""
        fluid = ctb.ThermState("nitrogen", P=3 * u.atm, T=400 * u.K)
        q_std = ctb.to_standard_flow(10 * u.ft**3 / u.min, fluid)
        expected = 10 * 3 * 293.15 / 400 * u.ft**3 / u.min
        self.assertApproxEqual(expected, q_std, uncertainty=2e-3)

    def test_standard_flow_state_not_set(self):
        """Volume flow of a fluid without a state is taken as standard flow."""
        flow = 0.125 * u.m**3 / u.min
        with self.assertLogs("CryoToolBox.flow", "WARNING"):
            q_std = ctb.to_standard_flow(flow, ctb.ThermState("nitrogen"))
        self.assertApproxEqual(flow, q_std, uncertainty=1e-9)

    @known_defect("THM-21")
    def test_standard_flow_warning_text(self):
        """The warning shows the flow value; now it is cut to "0.1"."""
        with self.assertLogs("CryoToolBox.flow", "WARNING") as logs:
            ctb.to_standard_flow(0.125 * u.m**3 / u.min, ctb.ThermState("nitrogen"))
        self.assertIn("0.125", logs.output[0])

    def test_equivalent_air_flow(self):
        """1000 scfm of a gas in scfm of air through the same orifice.

        Q_air = Q*(M/28.97)**0.5*C_air/C, API 520 table of C: 356 for k = 1.40,
        378 for k = 1.67. The gas is at standard temperature.
        """
        cases = (("air", 28.97, 356), ("nitrogen", 28.01, 356), ("helium", 4.003, 378))
        for name, M, C in cases:
            with self.subTest(fluid=name):
                fluid = ctb.ThermState(name, P=1 * u.atm, T=68 * u.degF)
                rho = (M * u.g / u.mol * u.atm / (u.R * 293.15 * u.K)).to("lb/ft^3")
                m_dot = 1000 * u.ft**3 / u.min * rho
                expected = 1000 * (M / 28.97) ** 0.5 * 356 / C * u.ft**3 / u.min
                q_air = ctb.to_scfma(m_dot, fluid)
                self.assertApproxEqual(expected, q_air, uncertainty=3e-3)
                m_calc = ctb.from_scfma(expected, fluid)
                self.assertApproxEqual(m_dot, m_calc, uncertainty=3e-3)

    def test_equivalent_air_flow_temperature(self):
        """Critical mass flow falls with T**0.5, so cold gas needs less area."""
        warm = ctb.ThermState("helium", P=1 * u.bar, T=320 * u.K)
        cold = ctb.ThermState("helium", P=1 * u.bar, T=80 * u.K)
        m_dot = 10 * u.g / u.s
        ratio = ctb.to_scfma(m_dot, warm) / ctb.to_scfma(m_dot, cold)
        self.assertApproxEqual(2, ratio.m_as(""), uncertainty=1e-3)


class FlowFacadeTest(unittest.TestCase):
    def test_flow_exports_legacy_helpers(self):
        self.assertIs(ctb.flow.to_scfma, ctb.to_scfma)
        self.assertIs(ctb.flow.from_scfma, ctb.from_scfma)
        self.assertIs(ctb.flow.to_standard_flow, ctb.to_standard_flow)
        self.assertIs(ctb.flow.to_mass_flow, ctb.to_mass_flow)

    def test_flow_exports_preferred_aliases(self):
        self.assertIs(ctb.flow.to_equiv_air, ctb.flow.to_scfma)
        self.assertIs(ctb.flow.from_equiv_air, ctb.flow.from_scfma)
        self.assertIs(ctb.flow.to_std_flow, ctb.flow.to_standard_flow)
        self.assertIs(ctb.flow.from_std_flow, ctb.flow.to_mass_flow)

    def test_air_equivalent_flow_round_trip(self):
        fluid = ctb.ThermState("nitrogen", P=3 * u.bar, T=290 * u.K)
        m_dot = 12.5 * u.g / u.s
        q_air = ctb.flow.to_equiv_air(m_dot, fluid)
        m_dot_roundtrip = ctb.flow.from_equiv_air(q_air, fluid)
        self.assertAlmostEqual(
            m_dot_roundtrip.to(u.g / u.s).magnitude,
            m_dot.to(u.g / u.s).magnitude,
            places=9,
        )

    def test_standard_flow_mass_round_trip(self):
        fluid = ctb.ThermState("nitrogen", P=3 * u.bar, T=290 * u.K)
        m_dot = 5.5 * u.g / u.s
        q_std = ctb.flow.to_std_flow(m_dot, fluid)
        m_dot_roundtrip = ctb.flow.from_std_flow(q_std, fluid)
        self.assertAlmostEqual(
            m_dot_roundtrip.to(u.g / u.s).magnitude,
            m_dot.to(u.g / u.s).magnitude,
            places=9,
        )
