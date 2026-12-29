"""Oxygen deficiency hazard (ODH) analysis.

Expected failure rates are written out here (FESHM 4240, Table 1 and 2), so that a
changed rate in the package tables makes a test fail. The document was not at hand
when these tests were written: the rates still need a check against it.
"""

import contextlib
import functools
import io
import sys
from math import log10, pi
from types import SimpleNamespace
from unittest import mock

from CoolProp.CoolProp import PropsSI

from CryoToolBox import odh
from tests.common import ApproxTestCase, ht, known_defect, Q_, setUpModule, u

CFM = u.ft**3 / u.min
M3_H = u.m**3 / u.hr
# Density of nitrogen at 68 degF and 14.696 psi
RHO_N2_STD = PropsSI("D", "T", 293.15, "P", 101325, "Nitrogen") * u.kg / u.m**3


@functools.cache
def ln2_mass_flux():
    """Choked mass flux of saturated liquid nitrogen at 100 psi, CoolProp only.

    Energy balance at constant entropy: velocity is sqrt(2 (h0 - h)). The choked
    flux is the largest density * velocity over all pressures down to ambient.
    The package integrates v dP instead.
    """
    P0, P_out = 100 * 6894.757, 101325
    h0 = PropsSI("H", "P", P0, "Q", 0, "Nitrogen")
    s0 = PropsSI("S", "P", P0, "Q", 0, "Nitrogen")
    flux = 0
    for i in range(1, 301):
        P = P0 - (P0 - P_out) * i / 300
        h = PropsSI("H", "P", P, "S", s0, "Nitrogen")
        rho = PropsSI("D", "P", P, "S", s0, "Nitrogen")
        flux = max(flux, rho * (2 * (h0 - h)) ** 0.5)
    return flux * u.kg / (u.s * u.m**2)


def ln2_leak_flow(area):
    """Standard flow through a hole; 0.62 is the usual sharp-edge coefficient."""
    return (0.62 * area * ln2_mass_flux() / RHO_N2_STD).to(CFM)


def room_oxygen(R, Q, hours, V=100, C=0.21, steps=5000):
    """Oxygen fraction of a well-mixed room, by stepping its balance in time.

    V in m^3; inert gas leak R and fan flow Q in m^3/h. A supply fan (Q > 0) adds
    fresh air. An exhaust fan (Q < 0) takes room gas, and fresh air replaces what
    the leak does not. The room pressure is constant: gas out = gas in.
    """
    air_in = Q if Q > 0 else max(-Q - R, 0)
    gas_out = air_in + R
    dt = hours / steps
    for _ in range(steps):
        C_mid = C + (0.21 * air_in - C * gas_out) / V * dt / 2
        C += (0.21 * air_in - C_mid * gas_out) / V * dt
    return C


class ODHTest(ApproxTestCase):
    """Leaks added to a source: failure rate, flow, duration, number of events."""

    def setUp(self):
        self.fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        self.source = odh.Source("Test source", self.fluid, 100 * u.L)
        # ASME B36.19, 3 inch SCH 10S: OD 3.5 inch, wall 0.12 inch
        self.pipe = ht.piping.Pipe(3, SCH=10, L=1 * u.m)
        self.D_t = 3.5 / 0.12
        self.bore = pi * (3.26 * u.inch) ** 2 / 4

    def assertLeaks(self, source, expected):
        """Compare the leaks with (rate per hour, hole area or flow, N) tuples."""
        rho = PropsSI("D", "P", 100 * 6894.757, "Q", 0, "Nitrogen") * u.kg / u.m**3
        inventory = 100 * u.L * rho / RHO_N2_STD
        self.assertEqual(len(expected), len(source.leaks))
        for (rate, hole, N_events), leak in zip(expected, source.leaks):
            with self.subTest(leak.name):
                q_std = hole if hole.check("[length]^3/[time]") else ln2_leak_flow(hole)
                self.assertApproxEqual(rate / u.hr, leak.failure_rate, 1e-6)
                self.assertApproxEqual(q_std, leak.q_std, 2e-3)
                self.assertApproxEqual(inventory / q_std, leak.tau, 2e-3)
                self.assertEqual(N_events, leak.N_events)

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

    def water_leak(self, P_out):
        """Water at 10 bar, 300 K through 1 mm^2: 0.62 A sqrt(2 dP / rho)."""
        rho = PropsSI("D", "P", 10e5, "T", 300, "Water") * u.kg / u.m**3
        rho_std = PropsSI("D", "P", 101325, "T", 293.15, "Water") * u.kg / u.m**3
        area = 1 * u.mm**2
        return 0.62 * area * (2 * rho * (10 * u.bar - P_out)) ** 0.5 / rho_std

    def test_hole_leak_liquid(self):
        """Water to atmosphere, against the incompressible orifice formula.

        1 %, because rounding decides if the last pressure step counts (REL-21).
        """
        water = ht.ThermState("water", P=10 * u.bar, T=300 * u.K)
        expected = self.water_leak(1.01325 * u.bar).to(CFM)
        self.assertApproxEqual(expected, odh.hole_leak(1 * u.mm**2, water), 1e-2)

    @known_defect("ODH-20")
    def test_hole_leak_back_pressure(self):
        """The same leak into 7.5 bar has a lower driving pressure."""
        water = ht.ThermState("water", P=10 * u.bar, T=300 * u.K)
        calc = odh.hole_leak(1 * u.mm**2, water, P_out=7.5 * u.bar)
        self.assertApproxEqual(self.water_leak(7.5 * u.bar).to(CFM), calc, 2e-2)

    def test_pipe_failure(self):
        zero_length_tube = ht.piping.Pipe(3, SCH=10)
        self.assertRaises(
            odh.ODHError, self.source.add_pipe_failure, zero_length_tube, self.fluid
        )
        # Pipe rates are per metre, weld rates per weld and per D/t
        L, N, D_t = 2, 3, self.D_t
        tube = ht.piping.Pipe(3, SCH=10, L=L * u.m)
        self.source.add_pipe_failure(tube, self.fluid, N_welds=N)
        expected = [
            (L * 1e-9, 10 * u.mm**2, 1),
            (L * 1e-10, 1000 * u.mm**2, 1),
            (L * 3e-11, self.bore, 1),
            (N * D_t * 2e-11, 10 * u.mm**2, N),
            (N * D_t * 2e-12, 1000 * u.mm**2, N),
            (N * D_t * 6e-13, self.bore, N),
        ]
        self.assertLeaks(self.source, expected)

    def test_pipe_failure_small_pipe(self):
        """FESHM 4240, Table 2: large leaks only for pipes above 2 inch."""
        tube = ht.piping.Pipe(2, SCH=10, L=1 * u.m)  # OD 2.375, wall 0.109 inch
        self.source.add_pipe_failure(tube, self.fluid)
        D_t = 2.375 / 0.109
        bore = pi * (2.157 * u.inch) ** 2 / 4
        expected = [
            (1e-9, 10 * u.mm**2, 1),
            (3e-11, bore, 1),
            (D_t * 2e-11, 10 * u.mm**2, 1),
            (D_t * 6e-13, bore, 1),
        ]
        self.assertLeaks(self.source, expected)

    def test_pipe_failure_no_welds(self):
        self.source.add_pipe_failure(self.pipe, self.fluid, N_welds=0)
        expected = [
            (1e-9, 10 * u.mm**2, 1),
            (1e-10, 1000 * u.mm**2, 1),
            (3e-11, self.bore, 1),
        ]
        self.assertLeaks(self.source, expected)

    def test_flange_failure(self):
        N = 2
        self.source.add_flange_failure(self.pipe, self.fluid, N=N)
        expected = [(N * 4e-7, 10 * u.mm**2, N), (N * 1e-9, self.bore, N)]
        self.assertLeaks(self.source, expected)

    def test_flange_failure_soft_gasket(self):
        """A soft gasket can also blow out, through the given area."""
        N = 2
        self.source.add_flange_failure(
            self.pipe,
            self.fluid,
            N=N,
            gasket_type="soft",
            blowout_area=500 * u.mm**2,
        )
        expected = [
            (N * 4e-7, 10 * u.mm**2, N),
            (N * 3e-8, 500 * u.mm**2, N),
            (N * 1e-9, self.bore, N),
        ]
        self.assertLeaks(self.source, expected)

    def test_valve_failure(self):
        N = 2
        self.source.add_valve_failure(self.pipe, self.fluid, N=N)
        expected = [(N * 1e-8, 10 * u.mm**2, N), (N * 5e-10, self.bore, N)]
        self.assertLeaks(self.source, expected)

    def test_line_failure(self):
        self.source.add_line_failure(
            self.pipe, self.fluid, N_welds=1, N_reinforced=1, N_soft=0, N_valves=1
        )
        expected = [
            (1e-9, 10 * u.mm**2, 1),
            (1e-10, 1000 * u.mm**2, 1),
            (3e-11, self.bore, 1),
            (self.D_t * 2e-11, 10 * u.mm**2, 1),
            (self.D_t * 2e-12, 1000 * u.mm**2, 1),
            (self.D_t * 6e-13, self.bore, 1),
            (4e-7, 10 * u.mm**2, 1),
            (1e-9, self.bore, 1),
            (1e-8, 10 * u.mm**2, 1),
            (5e-10, self.bore, 1),
        ]
        self.assertLeaks(self.source, expected)

    def test_line_failure_counts(self):
        """Each number reaches its own component, here all different."""
        self.source.add_line_failure(
            self.pipe, self.fluid, N_welds=2, N_reinforced=3, N_soft=4, N_valves=5
        )
        counts = [leak.N_events for leak in self.source.leaks]
        self.assertEqual([1] * 3 + [2] * 3 + [3] * 2 + [4] * 3 + [5] * 2, counts)

    def test_line_failure_blowout_area(self):
        """The blowout area given for the line reaches its soft gasket."""
        self.source.add_line_failure(
            self.pipe,
            self.fluid,
            N_welds=1,
            N_reinforced=0,
            N_soft=1,
            N_valves=0,
            blowout_area=500 * u.mm**2,
        )
        (blowout,) = [leak for leak in self.source.leaks if "blowout" in leak.name]
        self.assertApproxEqual(ln2_leak_flow(500 * u.mm**2), blowout.q_std, 2e-3)

    @known_defect("ODH-5")
    def test_line_failure_no_welds(self):
        """A line without welds still has the leaks of the pipe itself."""
        self.source.add_line_failure(
            self.pipe, self.fluid, N_welds=0, N_reinforced=0, N_soft=0, N_valves=0
        )
        rates = [leak.failure_rate.m_as(1 / u.hr) for leak in self.source.leaks]
        self.assertApproxEqual(1e-9 + 1e-10 + 3e-11, sum(rates), 1e-6)

    def test_rupture_flow_given(self):
        """A rupture flow set by the user replaces the full-bore flow."""
        q_rupture = 7000 * CFM  # Below the flow of the open bore
        self.source.add_line_failure(
            self.pipe,
            self.fluid,
            N_welds=1,
            N_reinforced=1,
            N_soft=1,
            N_valves=1,
            q_std_rupture=q_rupture,
        )
        flows = [
            leak.q_std
            for leak in self.source.leaks
            if "rupture" in leak.name or "blowout" in leak.name
        ]
        # Pipe, weld, two flanges, valve, and blowout of the soft gasket
        self.assertEqual(6, len(flows))
        for q_std in flows:
            self.assertApproxEqual(q_rupture, q_std, 1e-6)

    def test_dewar_insulation_failure(self):
        """FESHM 4240, Table 1: loss of vacuum 1e-6 per hour."""
        q_relief = 500 * CFM
        self.source.add_dewar_insulation_failure(q_relief)
        self.assertLeaks(self.source, [(1e-6, q_relief, 1)])

    def test_pressure_vessel_failure(self):
        """FESHM 4240, Table 2; a vacuum jacket relief sets the rupture area."""
        self.source.add_pressure_vessel_failure()
        self.source.add_pressure_vessel_failure(relief_area=300 * u.mm**2)
        expected = [
            (8e-8, 10 * u.mm**2, 1),
            (5e-9, 1000 * u.mm**2, 1),
            (8e-8, 10 * u.mm**2, 1),
            (5e-9, 300 * u.mm**2, 1),
        ]
        self.assertLeaks(self.source, expected)

    def test_const_leak(self):
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, Q=0)
        source = odh.Source("Test source", fluid, 100 * u.L)
        q_leak = 1 * u.ft**3 / u.min
        N_leaks = 5
        source.add_const_leak("Constant leak", fluid, q_leak, N=N_leaks)
        self.assertEqual(1, len(source.leaks))
        self.assertAlmostEqual(N_leaks * q_leak, source.leaks[0].q_std)

    def test_several_sources(self):
        """Four bottles, 3 fittings each: 12 times the rate, one bottle released."""
        source = odh.Source("Bottle", self.fluid, 100 * u.L, N=4)
        source.add_leak("Fitting", self.fluid, 1e-6 / u.hr, 10 * CFM, N=3)
        self.assertLeaks(source, [(12e-6, 10 * CFM, 12)])

    def test_several_sources_const_leak(self):
        """Constant leaks happen together, so their flows add up."""
        source = odh.Source("Bottle", self.fluid, 100 * u.L, N=4)
        source.add_const_leak("Purge", None, 10 * CFM, N=3)
        self.assertApproxEqual(120 * CFM, source.leaks[0].q_std, 1e-6)
        self.assertIs(self.fluid, source.leaks[0].fluid)

    def test_combine(self):
        """The combined source holds the mass of all its parts."""
        gas = ht.ThermState("nitrogen", P=100 * u.bar, T=300 * u.K)
        bottles = odh.Source("Bottle", gas, 50 * u.L, N=6)
        combined = odh.Source.combine(
            "Both", self.fluid, [self.source, bottles], N=2, PFD_isol_valve=0.1
        )
        rho_liq = PropsSI("D", "P", 100 * 6894.757, "Q", 0, "Nitrogen")
        rho_gas = PropsSI("D", "P", 100e5, "T", 300, "Nitrogen")
        mass = (0.1 * rho_liq + 6 * 0.05 * rho_gas) * u.kg
        self.assertApproxEqual(mass, combined.volume * RHO_N2_STD, 1e-4)
        self.assertApproxEqual(
            mass, (combined.liquid_volume * rho_liq * u.kg / u.m**3).to(u.kg), 1e-4
        )
        self.assertEqual((2, 0.1), (combined.N, combined.PFD_isol_valve))

    @known_defect("ODH-22")
    def test_combine_different_fluids(self):
        helium = ht.ThermState("helium", P=10 * u.bar, T=300 * u.K)
        other = odh.Source("Helium", helium, 1 * u.m**3)
        with self.assertRaises(odh.ODHError):
            odh.Source.combine("Both", self.fluid, [self.source, other])

    def printed_leaks(self):
        with contextlib.redirect_stdout(io.StringIO()) as text:
            self.source.print_leaks()
        return text.getvalue()

    def test_print_leaks(self):
        self.source.add_leak("Fitting", self.fluid, 1e-6 / u.hr, 10 * CFM)
        self.assertIn("Fitting", self.printed_leaks())

    @known_defect("ODH-23")
    def test_print_leaks_const_leak(self):
        self.source.add_const_leak("Purge", self.fluid, 10 * CFM)
        self.assertIn("Purge", self.printed_leaks())


class TableTest(ApproxTestCase):
    """Failure-rate tables of FESHM 4240."""

    def rates(self):
        """Yield (component, event, value), with nested tables flattened."""
        for component, events in (odh.TABLE_1 | odh.TABLE_2).items():
            for event, value in events.items():
                if isinstance(value, dict):
                    for key, nested in value.items():
                        yield component, f"{event}, {key}", nested
                else:
                    yield component, event, value

    def test_units(self):
        """Entries are per time, per length and time, an area, or per demand.

        "Orifice, Rupture" passes as a value per demand; its unit is open (ODH-26).
        """
        for component, event, value in self.rates():
            with self.subTest(component, event=event):
                if event.endswith("Area"):
                    self.assertTrue(value.check("[length]^2"))
                elif value.check("[]"):
                    self.assertTrue(0 < value.m_as("") < 1)
                elif component == "Piping":
                    self.assertTrue(value.check("1/[length]/[time]"))
                else:
                    self.assertTrue(value.check("1/[time]"))

    def test_larger_failure_is_rarer(self):
        """Within one component a larger opening always has the lower rate."""
        order = {
            "Compressor": ["Leak", "Component rupture"],
            "Fluid line": ["Leak", "Rupture"],
            "Flange, reinforced gasket": ["Leak", "Rupture"],
            "Flange, soft gasket": ["Leak", "Blowout", "Rupture"],
            "Piping": ["Small leak", "Large leak", "Rupture"],
            "Pipe weld": ["Small leak", "Large leak", "Rupture"],
            "Valve, motorized": ["External leak", "Rupture"],
            "Valve, pneumatic": ["External leak", "Rupture"],
            "Valve, check": ["External leak", "Rupture"],
            "Valve, manual": ["External leak", "Rupture"],
            "Vessel, pressure": ["Small leak", "Failure"],
        }
        tables = odh.TABLE_1 | odh.TABLE_2
        for component, events in order.items():
            entries = [tables[component][event] for event in events]
            rates = [
                entry["Failure rate"] if isinstance(entry, dict) else entry
                for entry in entries
            ]
            for larger, smaller in zip(rates, rates[1:]):
                with self.subTest(component):
                    self.assertGreater(larger, smaller)


class RoomOxygenTest(ApproxTestCase):
    """Oxygen concentration in the room, and what it means for people."""

    V = 100 * u.m**3
    R = 50 * M3_H
    # No fan, supply fan, exhaust fan below, equal to and above the leak
    FANS = (0, 80, -30, -50, -80)

    def test_conc_vent(self):
        """Against the balance stepped in time; flows in mixed units."""
        for Q in self.FANS:
            with self.subTest(Q=Q):
                calc = odh.conc_vent(self.V, self.R.to(CFM), Q * M3_H, 90 * u.min)
                self.assertApproxEqual(room_oxygen(50, Q, 1.5), calc, 1e-4)

    def test_conc_inf(self):
        """Against the same balance after 60 hours, when it no longer changes."""
        for Q in self.FANS:
            with self.subTest(Q=Q):
                calc = float(odh.conc_inf(self.V, self.R.to(CFM), Q * M3_H))
                self.assertAlmostEqual(room_oxygen(50, Q, 60), calc, delta=1e-6)

    def test_conc_after(self):
        """Recovery from 10 % oxygen: the same balance without a leak."""
        for Q in (80, -80):
            with self.subTest(Q=Q):
                calc = odh.conc_after(self.V, 0.1, Q * M3_H, 150 * u.min, 1 * u.hr)
                self.assertApproxEqual(room_oxygen(0, Q, 1.5, C=0.1), calc, 1e-4)
        self.assertApproxEqual(
            0.1, odh.conc_after(self.V, 0.1, 0 * M3_H, 5 * u.hr, 1 * u.hr), 1e-6
        )

    @known_defect("ODH-27")
    def test_O2_release_larger_than_room(self):
        """The oxygen fraction cannot be negative."""
        O2 = odh.O2_sudden_release(1.5 * self.V, self.V)
        self.assertGreaterEqual(O2, 0)

    def test_O2_sudden_release(self):
        """5 m^3 of inert gas into 100 m^3: oxygen balance written by hand."""
        release = 5000 * u.L
        # The gas pushes out 5 m^3 of clean air and 95 m^3 of air stays
        trapped = odh.O2_sudden_release(release, self.V)
        self.assertApproxEqual(0.21 * 95 / 100, trapped, 1e-6)
        # All 100 m^3 of air mix into 105 m^3
        mixed = odh.O2_sudden_release(release, self.V, escape=True)
        self.assertApproxEqual(0.21 * 100 / 105, mixed, 1e-6)

    def test_fatality_prob(self):
        """SLAC-I-730-0A06C-001, 2.2.3 (from FESHM 4240): 1 at 8.8 % oxygen, 1e-7
        at 18 %, zero above, and a straight line on a logarithmic scale between.

        The tolerance of 0.3 decades covers a barometric pressure of 740 to
        760 mmHg (decision D14).
        """
        self.assertEqual(1, odh.fatality_prob(0))
        self.assertEqual(1, odh.fatality_prob(0.087))
        self.assertEqual(0, odh.fatality_prob(0.185))
        self.assertEqual(0, odh.fatality_prob(0.21))
        for O2 in (0.0885, 0.1, 0.134, 0.16, 0.1795):
            with self.subTest(O2=O2):
                exponent = -7 * (O2 - 0.088) / (0.18 - 0.088)
                calc = log10(odh.fatality_prob(O2))
                self.assertAlmostEqual(exponent, calc, delta=0.3)


class SystemTest(ApproxTestCase):
    """Availability of fans and power."""

    def test_prob_m_of_n(self):
        """Hand cases with at most one unit failed; one unit fails with
        lambda * T / 2 = 2e-5 * 100 / 2 = 1e-3.

        More failed units at once depend on how the tests are timed (ODH-18).
        """
        T, rate = 100 * u.hr, 2e-5 / u.hr
        self.assertApproxEqual(1e-3, odh.prob_m_of_n(0, 1, T, rate), 1e-2)
        self.assertApproxEqual(0.999, odh.prob_m_of_n(1, 1, T, rate), 1e-4)
        self.assertApproxEqual(
            4 * 1e-3 * 0.999**3, odh.prob_m_of_n(3, 4, T, rate), 1e-2
        )
        self.assertApproxEqual(0.999**4, odh.prob_m_of_n(4, 4, T, rate), 1e-4)

    def test_prob_m_of_n_sum(self):
        """Some number of units always works, here with half of them failed."""
        for n in range(1, 5):
            with self.subTest(n=n):
                probs = [
                    odh.prob_m_of_n(m, n, 1000 * u.hr, 1e-3 / u.hr)
                    for m in range(n + 1)
                ]
                self.assertApproxEqual(1, sum(probs), 1e-6)

    def test_PFD_avg(self):
        """IEC 61508-6, one channel: l_du (T/2 + MTTR) + l_dd MTTR."""
        calc = odh.PFD_avg(2e-6 / u.hr, 5e-5 / u.hr, 1000 * u.hr, 0.5 * u.day)
        self.assertApproxEqual(2e-6 * 512 + 5e-5 * 12, calc, 1e-6)

    def test_fan_flowrates(self):
        """Three fans: 0 to 3 of them run, each with the flow of one fan."""
        vent = odh.BuildVent(1000 * CFM, 3, 200 * u.hr, lambda_fan=1e-5 / u.hr)
        probs, flows, numbers = zip(*vent.fan_flowrates())
        self.assertEqual((0, 1, 2, 3), numbers)
        for m, Q in enumerate(flows):
            self.assertAlmostEqual(1000 * m, Q.m_as(CFM), places=6)
        # One fan fails with 1e-5 * 200 / 2 = 1e-3
        self.assertApproxEqual(3 * 1e-3 * 0.999**2, probs[2], 1e-2)
        self.assertApproxEqual(1, sum(probs), 1e-6)

    def test_flow_without_fans(self):
        """Air supply of 300 CFM when no fan runs, as BuildVent describes it.

        A supply independent of the fans stays, one made by the fans stops, and
        nothing runs without power.
        """
        for independent, flow in ((True, 300), (False, 0)):
            with self.subTest(independent=independent):
                vent = odh.BuildVent(
                    1000 * CFM,
                    1,
                    30 * u.day,
                    min_vent=300 * CFM,
                    indep_vent=independent,
                )
                _, Q, _ = vent.fan_flowrates()[0]
                self.assertAlmostEqual(flow, Q.m_as(CFM), places=6)
                no_power = vent.const_vent(odh.FailCase.POWER)
                self.assertAlmostEqual(0, no_power.m_as(CFM), places=6)

    def test_odh_system_rates(self):
        """Written out only to detect a change: 2e-3 per demand, 2.3e-6 per hour.

        The package takes them from "J. Anderson's analysis", which was not at hand.
        """
        self.assertApproxEqual(2e-3, odh.PFD_ODH, 1e-6)
        self.assertApproxEqual(2.3e-6 / u.hr, odh.lambda_ODH, 1e-6)

    def test_fan_failure_rate(self):
        """FESHM 4240, Table 2: a fan fails 9e-6 per hour, tested every 30 days."""
        vent = odh.BuildVent(1000 * CFM, 1, 30 * u.day)
        self.assertApproxEqual(9e-6 * 720 / 2, vent.fan_flowrates()[0][0], 1e-2)

    @known_defect("ODH-18")
    def test_two_fans_failed(self):
        """Both fans are tested together, so both are oldest at the same time.

        Time average of (lambda t)^2 over the test period: (lambda T)^2 / 3.
        """
        vent = odh.BuildVent(1000 * CFM, 2, 200 * u.hr, lambda_fan=1e-5 / u.hr)
        self.assertApproxEqual(2e-3**2 / 3, vent.fan_flowrates()[0][0], 1e-2)

    @known_defect("ODH-15")
    def test_vent_info(self):
        self.assertIn("2 fans", odh.BuildVent(1000 * CFM, 2, 30 * u.day).info())

    def test_power(self):
        """FESHM 4240, Table 1: 3e-4 per demand, 1e-4 per hour; with a backup
        both have to fail."""
        self.assertApproxEqual(3e-4, odh.BuildPower().pfd, 1e-6)
        self.assertApproxEqual(1e-4 / u.hr, odh.BuildPower().lambda_power, 1e-6)
        self.assertApproxEqual(3e-6, odh.BuildPower(backup_pfd=0.01).pfd, 1e-6)

    def test_power_info(self):
        self.assertIn("Power", odh.BuildPower().info())

    @known_defect("ODH-24")
    def test_power_info_float(self):
        """``power_pfd`` is documented as a float."""
        self.assertIn("Power", odh.BuildPower(power_pfd=1e-3).info())


class VolumeTest(ApproxTestCase):
    """Fatality rate, class and reports of a room."""

    def hall(self, **power):
        """1000 m^3 with one supply fan of 10000 m^3/h, tested every 30 days."""
        return odh.Volume(
            "Hall",
            1000 * u.m**3,
            build_vent=odh.BuildVent(10000 * M3_H, 1, 30 * u.day),
            build_power=odh.BuildPower(**power),
        )

    def dewar(self):
        """4 m^3 of liquid nitrogen, more than two room volumes of gas."""
        fluid = ht.ThermState("nitrogen", P=2 * u.bar, Q=0)
        return odh.Source("Dewar", fluid, 4 * u.m**3)

    def test_event_tree_case(self):
        """The leak below is fatal without the fan and harmless with it.

        The limits leave a margin, so that the exact fatality curve (D14) has no
        influence on the event tree.
        """
        inventory = self.dewar().volume
        self.assertGreater(inventory, 2000 * u.m**3)
        room, leak, duration = 1000 * u.m**3, 500 * M3_H, inventory / (500 * M3_H)
        self.assertLess(odh.conc_vent(room, leak, 0 * M3_H, duration), 0.05)
        self.assertGreater(odh.conc_vent(room, leak, 10000 * M3_H, duration), 0.195)

    @known_defect("ODH-1")
    def test_event_tree(self):
        """Fatality rate of one leak, summed by hand over the event tree.

        The leak (1e-4 per hour) is fatal when the fan does not run:
        - no power: 3e-4 per demand (FESHM 4240, Table 1);
        - power, but the ODH system fails: 2e-3 (package default);
        - power and ODH system, but the fan fails: 9e-6 per hour, 720 h between
          tests, average 9e-6 * 720 / 2.
        """
        power, system, fan = 3e-4, 2e-3, 9e-6 * 720 / 2
        no_fan = power + (1 - power) * (system + (1 - system) * fan)
        source = self.dewar()
        source.add_leak("Leak", source.fluid, 1e-4 / u.hr, 500 * M3_H)
        hall = self.hall()
        with contextlib.redirect_stdout(io.StringIO()):
            hall.odh([source])
        self.assertApproxEqual(1e-4 * no_fan / u.hr, hall.phi, 5e-3)

    @known_defect("ODH-1")
    def test_event_tree_const_leak(self):
        """The same leak, but permanent: it is fatal once the ventilation stops.

        - power fails: 1e-4 per hour (FESHM 4240, Table 1);
        - ODH system fails: 2.3e-6 per hour (package default);
        - fan fails: 9e-6 per hour (FESHM 4240, Table 2).
        The supply is empty only after two room volumes, so it does not matter
        whether it is refilled (D13).
        """
        source = self.dewar()
        source.add_const_leak("Leak", source.fluid, 500 * M3_H)
        hall = self.hall()
        with contextlib.redirect_stdout(io.StringIO()):
            hall.odh([source])
        self.assertApproxEqual((1e-4 + 2.3e-6 + 9e-6) / u.hr, hall.phi, 5e-3)

    def test_planned_outage_too_long(self):
        """Without an end of the outage the same purge as below is refused."""
        source = self.dewar()
        source.add_const_leak("Purge", source.fluid, 20 * M3_H)
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(odh.ConstLeakTooLong):
                self.hall().odh([source], power_outage=True)

    @known_defect("ODH-12")
    def test_planned_outage(self):
        """20 m^3/h for a one-hour outage leaves 0.21 exp(-0.02) = 20.6 % oxygen,
        so the constant leak is acceptable."""
        source = self.dewar()
        source.add_const_leak("Purge", source.fluid, 20 * M3_H)
        with contextlib.redirect_stdout(io.StringIO()):
            self.hall(max_outage=1 * u.hr).odh([source], power_outage=True)

    def bottles(self, volume, N=1):
        """Nitrogen at standard conditions, so the volume is the inventory."""
        fluid = ht.ThermState("nitrogen", P=ht.P_NTP, T=ht.T_NTP)
        return odh.Source("Bottle", fluid, volume, N=N)

    def test_screening(self):
        """SLAC-I-730-0A06C-001, 2: no analysis if a complete release leaves 18 %
        oxygen; 0.21 (1 - x) = 0.18 at x = 0.143 room volumes."""
        for volume, safe in ((140, True), (146, False)):
            with self.subTest(volume=volume):
                source = self.bottles(volume * u.m**3)
                source.add_leak("Leak", source.fluid, 1e-6 / u.hr, 1 * M3_H)
                self.assertEqual(safe, self.hall()._is_safe(source))

    @known_defect("ODH-4")
    def test_screening_several_sources(self):
        """Ten bottles that all leak hold one room volume, not a tenth of it."""
        source = self.bottles(100 * u.m**3, N=10)
        source.add_const_leak("Purge", source.fluid, 1 * M3_H)
        self.assertFalse(self.hall()._is_safe(source))

    def analyzed_hall(self, *phis):
        """Hall with one made-up failure mode per fatality rate (per hour)."""
        hall = self.hall()
        fluid = ht.ThermState("nitrogen", P=2 * u.bar, Q=0)
        hall.fail_modes = [
            SimpleNamespace(
                name=f"leak {i}",
                source=SimpleNamespace(name="Dewar"),
                fluid=fluid,
                case="Fan failure",
                scenario="Fan failure",
                phi=phi / u.hr,
                O2_conc=0.1,
                leak_fr=1e-2 / u.hr,
                P_i=5e-3 / u.hr,
                F_i=phi / 5e-3,
                outage=False,
                q_leak=500 * M3_H,
                tau=2 * u.hr,
                Q_fan=0 * M3_H,
                N_fan=i,
                N=1,
                is_const=False,
            )
            for i, phi in enumerate(phis)
        ]
        return hall

    def test_odh_class(self):
        """SLAC-I-730-0A06C-001, Table 1: limits 1e-7, 1e-5 and 1e-3 per hour."""
        cases = (
            (0, (4e-8, 5e-8)),
            (1, (6e-8, 5e-8)),
            (1, (4e-6, 5e-6)),
            (2, (6e-6, 5e-6)),
            (2, (4e-4, 5e-4)),
        )
        for odh_class, phis in cases:
            with self.subTest(phis=phis):
                hall = self.analyzed_hall(*phis)
                self.assertApproxEqual(sum(phis) / u.hr, hall.phi, 1e-6)
                self.assertEqual(odh_class, hall.odh_class)

    def test_odh_class_above_limit(self):
        """2e-3 per hour is above class 2. An error or a higher class is accepted,
        because the result wanted here is open (ODH-16)."""
        hall = self.analyzed_hall(2e-3)
        try:
            odh_class = hall.odh_class
        except odh.ODHError:
            return
        self.assertGreater(odh_class, 2)

    @known_defect("ODH-14")
    def test_odh_class_no_failure_modes(self):
        """Nothing left after the screening: no risk, class 0."""
        self.assertEqual(0, self.analyzed_hall().odh_class)

    def test_make_doc_table(self):
        """Highest rate first; rates below the given limit are left out."""
        hall = self.analyzed_hall(1e-8, 1e-6, 1e-7)
        header, _, *rows = hall.make_doc_table(sens=5e-8 / u.hr)
        self.assertEqual(["Dewar leak 1", "Dewar leak 2"], [row[0] for row in rows])
        self.assertEqual([1e-6, 1e-7], [float(row[-1]) for row in rows])
        duration = rows[0][header.index("Duration, min")]
        self.assertEqual(120, float(duration))

    def excel_cells(self, hall):
        """Return {(row, column): value} of the Excel report.

        A stand-in replaces xlsxwriter, which is optional and writes files only.
        """
        xlsxwriter = mock.MagicMock()
        with mock.patch.dict(sys.modules, xlsxwriter=xlsxwriter):
            hall.make_excel_table()
        workbook = xlsxwriter.Workbook.return_value.__enter__.return_value
        write = workbook.add_worksheet.return_value.write
        return {call.args[:2]: call.args[2] for call in write.call_args_list}

    def test_excel_total(self):
        cells = self.excel_cells(self.analyzed_hall(2e-6, 3e-6))
        total = {
            label: cells[row, column + 1]
            for (row, column), label in cells.items()
            if label in ("Total fatality rate, 1/hr", "ODH class")
        }
        self.assertApproxEqual(5e-6, total["Total fatality rate, 1/hr"], 1e-6)
        self.assertEqual(1, total["ODH class"])

    def excel_row(self, **values):
        """First data row as {header: value}; ``values`` change the failure mode."""
        hall = self.analyzed_hall(2e-6)
        vars(hall.fail_modes[0]).update(values)
        cells = self.excel_cells(hall)
        return {
            header.strip(): cells[1, column]
            for (row, column), header in cells.items()
            if row == 0
        }

    def test_excel_leak_columns(self):
        """Values below their headers, for four leaks of 1e-2 per hour in total.

        1 m^3/h is 35.3147/60 cubic feet per minute.
        """
        row = self.excel_row(N=4, N_fan=1, Q_fan=1000 * M3_H)
        for header, expected in {
            "Event failure rate, 1/hr": 1e-2 / 4,
            "# of": 4,
            "Total failure rate, 1/hr": 1e-2,
            "Leak rate, SCFM": 500 * 35.3147 / 60,
            "# fans working": 1,
            "Fan rate, SCFM": 1000 * 35.3147 / 60,
            "Event duration, min": 120,
            "Oxygen concentration": 0.1,
        }.items():
            with self.subTest(header):
                self.assertApproxEqual(expected, row[header], 1e-5)

    @known_defect("ODH-3")
    def test_excel_fatality_columns(self):
        """The same for the last columns; case probability is 5e-3 / 1e-2."""
        row = self.excel_row()
        self.assertApproxEqual(2e-6, float(row["Fatality rate, 1/hr"]), 1e-6)
        self.assertApproxEqual(2e-6 / 5e-3, float(row["Fatality prob"]), 1e-6)
        self.assertApproxEqual(0.5, float(row["Case prob"]), 1e-6)
