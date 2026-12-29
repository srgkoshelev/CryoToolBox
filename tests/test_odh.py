"""Oxygen deficiency hazard (ODH) analysis."""

import unittest
from math import pi

from CryoToolBox import odh
from tests.common import ApproxTestCase, ht, Q_, setUpModule, u


class ODHTest(ApproxTestCase):
    """Set of tests for basic functionality of ODH analysis"""

    def test_hole_leak_Crane_7_23(self):
        fluid = ht.ThermState("water", P=Q_(4.4, u.inHg) + ht.P_NTP, T=Q_(60, u.degF))
        d_hole = 2 * u.inch
        area = pi * d_hole**2 / 4
        self.assertApproxEqual(
            106 * u.gal / u.min, odh.hole_leak(area, fluid), uncertainty=0.05
        )
        # Crane gives 131 gal/min for flow
        # difference in equations gives 20 % difference

    def test_hole_leak_voirin(self):
        P_150 = Q_(150, u.psig)
        P_15 = Q_(15, u.psig)
        T = Q_(60, u.degF)
        V_flux_150 = 2.856 * u.ft**3 / (u.min * u.mm**2)
        V_flux_15 = 0.515 * u.ft**3 / (u.min * u.mm**2)

        area = 1 * u.mm**2  # Chosen for simplicity
        fluid = ht.ThermState("nitrogen", P=P_150, T=T)
        m_dot = ht.odh.hole_leak(area, fluid)
        self.assertApproxEqual(V_flux_150 * area, m_dot)
        fluid = ht.ThermState("nitrogen", P=P_15, T=T)
        m_dot = ht.odh.hole_leak(area, fluid)
        self.assertApproxEqual(V_flux_15 * area, m_dot)

    def test_pipe_failure(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        zero_length_tube = ht.piping.Pipe(3, SCH=10)
        self.assertRaises(
            odh.ODHError, source.add_pipe_failure, zero_length_tube, fluid
        )
        N = 2
        tube = ht.piping.Pipe(3, SCH=10, L=N * 1 * u.m)
        D_t = tube.OD / tube.wall
        source.add_pipe_failure(tube, fluid, N_welds=N)
        leaks = [
            odh.Leak(
                "",
                fluid,
                N * 1e-9 / u.hr,
                odh.hole_leak(10 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "",
                fluid,
                N * 1e-10 / u.hr,
                odh.hole_leak(1000 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "", fluid, N * 3e-11 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "",
                fluid,
                N * 2e-11 * D_t / u.hr,
                odh.hole_leak(10 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "",
                fluid,
                N * 2e-12 * D_t / u.hr,
                odh.hole_leak(1000 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "",
                fluid,
                N * 6e-13 * D_t / u.hr,
                odh.hole_leak(tube.area, fluid),
                0 * u.s,
                1,
            ),
        ]
        self.assertEqual(len(leaks), len(source.leaks))
        for leak1, leak2 in zip(leaks, source.leaks):
            self.assertAlmostEqual(leak1.failure_rate, leak2.failure_rate)
            self.assertAlmostEqual(leak1.q_std, leak2.q_std)
            self.assertAlmostEqual(source.volume / leak1.q_std, leak2.tau)

    def test_flange_failure(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        tube = ht.piping.Pipe(3, SCH=10, L=1 * u.m)
        N = 2
        source.add_flange_failure(tube, fluid, N=N)
        leaks = [
            odh.Leak(
                "",
                fluid,
                N * 4e-7 / u.hr,
                odh.hole_leak(10 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "", fluid, N * 1e-9 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
        ]
        self.assertEqual(len(leaks), len(source.leaks))
        for leak1, leak2 in zip(leaks, source.leaks):
            self.assertAlmostEqual(leak1.failure_rate, leak2.failure_rate)
            self.assertAlmostEqual(leak1.q_std, leak2.q_std)
            self.assertAlmostEqual(source.volume / leak1.q_std, leak2.tau)

    def test_valve_failure(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        tube = ht.piping.Pipe(3, SCH=10, L=1 * u.m)
        N = 2
        source.add_valve_failure(tube, fluid, N=N)
        leaks = [
            odh.Leak(
                "",
                fluid,
                N * 1e-8 / u.hr,
                odh.hole_leak(10 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "", fluid, N * 5e-10 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
        ]
        self.assertEqual(len(leaks), len(source.leaks))
        for leak1, leak2 in zip(leaks, source.leaks):
            self.assertAlmostEqual(leak1.failure_rate, leak2.failure_rate)
            self.assertAlmostEqual(leak1.q_std, leak2.q_std)
            self.assertAlmostEqual(source.volume / leak1.q_std, leak2.tau)

    def test_line_failure(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        tube = ht.piping.Pipe(3, SCH=10, L=1 * u.m)
        source.add_line_failure(
            tube, fluid, N_welds=1, N_reinforced=1, N_soft=0, N_valves=1
        )
        D_t = tube.OD / tube.wall
        leaks = [
            odh.Leak(
                "", fluid, 1e-9 / u.hr, odh.hole_leak(10 * u.mm**2, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "",
                fluid,
                1e-10 / u.hr,
                odh.hole_leak(1000 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "", fluid, 3e-11 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "",
                fluid,
                2e-11 * D_t / u.hr,
                odh.hole_leak(10 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "",
                fluid,
                2e-12 * D_t / u.hr,
                odh.hole_leak(1000 * u.mm**2, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "",
                fluid,
                6e-13 * D_t / u.hr,
                odh.hole_leak(tube.area, fluid),
                0 * u.s,
                1,
            ),
            odh.Leak(
                "", fluid, 4e-7 / u.hr, odh.hole_leak(10 * u.mm**2, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "", fluid, 1e-9 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "", fluid, 1e-8 / u.hr, odh.hole_leak(10 * u.mm**2, fluid), 0 * u.s, 1
            ),
            odh.Leak(
                "", fluid, 5e-10 / u.hr, odh.hole_leak(tube.area, fluid), 0 * u.s, 1
            ),
        ]
        self.assertEqual(len(leaks), len(source.leaks))
        for leak1, leak2 in zip(leaks, source.leaks):
            self.assertAlmostEqual(leak1.failure_rate, leak2.failure_rate)
            self.assertAlmostEqual(leak1.q_std, leak2.q_std)
            self.assertAlmostEqual(source.volume / leak1.q_std, leak2.tau)

    def test_const_leak(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        q_leak = 1 * u.ft**3 / u.min
        N_leaks = 5
        source.add_const_leak("Constant leak", fluid, q_leak, N=N_leaks)
        self.assertEqual(1, len(source.leaks))
        self.assertAlmostEqual(N_leaks * q_leak, source.leaks[0].q_std)
