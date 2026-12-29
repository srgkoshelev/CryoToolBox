"""Piping elements, flow, pressure design and tables."""

import unittest
from math import log, log10, pi, sin, sqrt, tan
from unittest.mock import MagicMock, patch

import CoolProp
import numpy as np
import pint
from scipy.optimize import brentq

import CryoToolBox as ctb
from tests.common import (
    ApproxTestCase,
    ht,
    known_defect,
    needs_two_phase_viscosity,
    Q_,
    setUpModule,
    u,
)


def colebrook(Re, eps_r):
    """Darcy friction factor from the implicit Colebrook equation."""
    f = 0.02
    for _ in range(50):
        f = (-2 * log10(eps_r / 3.7 + 2.51 / (Re * sqrt(f)))) ** -2
    return f


def tube_with_K(K, ID=1 * u.cm):
    """Tube with a fixed loss coefficient, so that friction plays no role."""
    tube = ht.piping.Tube(ID, L=1 * u.m)
    tube.K = MagicMock(return_value=K)
    return tube


def fanno_K(fluid, m_dot, area, P_out, state="static", steps=100):
    """Loss coefficient that brings ``fluid`` to ``P_out`` in adiabatic flow.

    Independent of the package: real-gas CoolProp states and the balances
    energy    h + G**2 / (2 * rho**2) = const
    momentum  dK = -2 * rho * dP / G**2 + 2 * d(ln(rho))
    ``state`` says if ``fluid`` holds static or total inlet conditions.
    """
    P1, T1 = fluid.P.m_as(u.Pa), fluid.T.m_as(u.K)
    G = (m_dot / area).m_as(u.kg / u.s / u.m**2)
    gas = CoolProp.AbstractState("HEOS", fluid.name)
    gas.update(CoolProp.PT_INPUTS, P1, T1)
    h_total = gas.hmass()
    if state == "total":
        s = gas.smass()

        def energy(P):
            gas.update(CoolProp.PSmass_INPUTS, P, s)
            return h_total - gas.hmass() - (G / gas.rhomass()) ** 2 / 2

        P1 = brentq(energy, 0.6 * P1, P1)
        energy(P1)
    else:
        h_total += (G / gas.rhomass()) ** 2 / 2
    rho = gas.rhomass()
    dP = (P1 - P_out.m_as(u.Pa)) / steps
    K = 0
    for i in range(1, steps + 1):
        rho_old = rho
        for _ in range(10):
            h = h_total - (G / rho) ** 2 / 2
            gas.update(CoolProp.HmassP_INPUTS, h, P1 - i * dP)
            rho = gas.rhomass()
        K += (rho + rho_old) * dP / G**2 + 2 * log(rho / rho_old)
    return K


class PipingTest(unittest.TestCase):
    """Piping checks, mostly taken from textbooks."""

    def assertApproxEqual(self, expected, calculated, uncertainty=0.05):
        error = float(abs(expected - calculated) / abs(expected))
        if isinstance(expected, u.Quantity) and isinstance(calculated, u.Quantity):
            unit = expected.units
            calculated.ito(unit)
        assert error < uncertainty, (
            f"Calculated value {calculated:g} is not within {uncertainty:.1%} of "
            + f"expected value {expected:g}"
        )

    def test_create_pipes(self):
        # vj_pipe = ht.piping.VJPipe(Q_('1 inch'), VJ_D=Q_('2 inch'))
        entrance = ht.piping.Entrance(Q_("1 inch"))
        pipe_exit = ht.piping.Exit(Q_("1 inch"))
        orifice = ht.piping.Orifice(Q_("1 inch"))
        c_orifice = ht.piping.ConicOrifice(1, Q_("3/4 inch"))
        annulus = ht.piping.Annulus(Q_("1 inch"), Q_("3/4 inch"))
        pipe_tee = ht.piping.PipeTee(Q_("1 inch"), N=2)
        tee = ht.piping.Tee(Q_("1 inch"), N=2)
        valve = ht.piping.Valve(Q_("1 inch"), 1)
        # g_valve = ht.piping.GlobeValve(Q_('1 inch'))
        # print(f'Generated {g_valve}')
        # v_cone = ht.piping.VCone(Q_('1 inch'), 0.7, 1)
        # print(f'Generated {v_cone}')
        cont = ht.piping.Contraction(1 * u.inch, 0.5 * u.inch)
        enl = ht.piping.Enlargement(0.5 * u.inch, 1 * u.inch)
        test_state = ht.AIR
        piping = [
            entrance,
            pipe_exit,
            orifice,
            c_orifice,
            annulus,
            pipe_tee,
            tee,
            valve,
            # g_valve, v_cone,
            cont,
            enl,
        ]
        for row in ht.piping.volume(piping):
            self.assertEqual(0, float(row[-1]))  # no element has a length
        # The valve makes up 97 % of this pressure drop; the other elements are
        # checked in LossCoefficientTest.test_series_loss_is_sum_of_elements
        dP = ht.piping.dP_incomp(Q_("10 g/s"), test_state, piping)
        self.assertApproxEqual(21.2 * u.psi, dP)

    def test_f_Darcy(self):
        eps_smooth = 0.0018 * u.inch
        Re = 1e8
        ID = 0.2 * u.inch
        eps_r = eps_smooth / ID
        self.assertApproxEqual(0.0368, ht.piping.f_Darcy(Re, eps_r))
        ID = 0.4 * u.inch
        eps_r = eps_smooth / ID
        self.assertApproxEqual(0.0296, ht.piping.f_Darcy(Re, eps_r))
        ID = 1 * u.inch
        eps_r = eps_smooth / ID
        self.assertApproxEqual(0.0228, ht.piping.f_Darcy(Re, eps_r))
        ID = 2 * u.inch
        eps_r = eps_smooth / ID
        self.assertApproxEqual(0.0191, ht.piping.f_Darcy(Re, eps_r))
        eps_r = 0.006
        Re = 1e5
        self.assertApproxEqual(0.033, ht.piping.f_Darcy(Re, eps_r))
        eps_r = 0.006
        Re = 1e3
        self.assertApproxEqual(64 / Re, ht.piping.f_Darcy(Re, eps_r))

    def test_Crane_4_22(self):
        """Crane TP-410 example 4-22, metric: air at 1.33 bar gauge, 1.76 m3/min.

        Was disabled: the Piping class is gone, 7 decimal places cannot match a
        three-digit result, and m_dot_incomp refuses this pressure drop (57 % of
        inlet pressure). Crane uses the net expansion factor Y instead, which is
        not in the package, so it is applied here to the result of K_piping.
        """
        air = ht.ThermState("air", P=2.343 * u.bar, T=Q_(40, u.degC))
        pipe = ht.piping.Pipe(1 / 2, SCH=80, L=3 * u.m)
        piping = [pipe, ht.piping.Exit(pipe.ID)]
        dP = 1.33 * u.bar
        Y = 0.76  # Expansion factor as given in the example
        std_air = ht.ThermState("air", P=1 * u.atm, T=Q_(15, u.degC))
        q_expected = 1.76 * u.m**3 / u.min
        m_dot = q_expected * std_air.Dmass
        K, area = ht.piping.K_piping(m_dot, air, piping)
        m_dot_calc = Y * area * (2 * air.Dmass * dP / K) ** 0.5
        q_calc = (m_dot_calc / std_air.Dmass).to(u.m**3 / u.min)
        self.assertApproxEqual(q_expected, q_calc, uncertainty=0.01)

    def test_Crane_7_16(self):
        air = ht.ThermState("air", P=Q_(65, u.psig), T=Q_(110, u.degF))
        pipe = ht.piping.Pipe(1, SCH=40, L=75 * u.ft)
        flow = 100 * u.ft**3 / u.min
        m_dot = flow * ht.AIR.Dmass
        piping = [pipe, ht.piping.Exit(pipe.ID)]
        dP = ht.piping.dP_incomp(m_dot, air, piping)
        self.assertApproxEqual(2.61, dP.m_as(u.psi))
        dP_isot = ht.piping.dP_isot(m_dot, air, pipe)
        self.assertApproxEqual(2.61, dP_isot.m_as(u.psi))

    def test_Crane_7_21(self):
        Sg = 0.42
        k = 1.4
        P1 = Q_(125, u.psig).to_base_units()
        T1 = Q_(140, u.degF).to_base_units()
        f_crane = 0.0175
        critical_pressure_ratio = 0.657

        pipe = ht.piping.Pipe(3, SCH=40, L=20 * u.ft)
        K_pipe = f_crane * pipe.L / pipe.ID
        K_total = K_pipe + ht.piping.Entrance(pipe.ID).K() + ht.piping.Exit(pipe.ID).K()

        self.assertApproxEqual(600, T1.m_as(u.degR), uncertainty=0.001)
        self.assertApproxEqual(0.0175, pipe.f_T(), uncertainty=0.02)
        self.assertApproxEqual(1.369, K_pipe, uncertainty=0.001)
        self.assertApproxEqual(2.87, K_total, uncertainty=0.001)

        q_crane = 1028000 * u.ft**3 / u.hr

        air_std_crane = ht.ThermState("air", P=ctb.P_STD, T=Q_(60, u.degF))
        rho_std = Sg * air_std_crane.Dmass
        rho_1 = rho_std * (P1 / ctb.P_STD) * (ctb.T_STD / T1)

        coke_oven_gas = MagicMock()
        coke_oven_gas.gamma = k
        coke_oven_gas.P = P1
        coke_oven_gas.T = T1
        coke_oven_gas.Dmass = rho_1
        coke_oven_gas.speed_sound = (k * P1 / rho_1) ** 0.5
        coke_oven_gas.viscosity = 1e-6 * u.Pa * u.s

        pipe.K = MagicMock(return_value=K_total)
        m_dot_adiab = ht.piping.m_dot_adiab(
            coke_oven_gas, pipe, P_out=ctb.P_STD, state="static"
        )
        q_adiab = (m_dot_adiab / rho_std).to(u.ft**3 / u.hr)
        self.assertApproxEqual(q_crane, q_adiab, uncertainty=0.03)

        M1 = ht.piping.Mach(
            coke_oven_gas, ht.piping.velocity(coke_oven_gas, m_dot_adiab, pipe.area)
        )
        K_lim = ht.piping.K_lim(M1, k)
        self.assertApproxEqual(K_total, K_lim, uncertainty=1e-6)

        dP_adiab = ht.piping.dP_adiab(m_dot_adiab, coke_oven_gas, pipe, state="static")
        self.assertApproxEqual(
            critical_pressure_ratio,
            (dP_adiab / P1).to_base_units().magnitude,
            uncertainty=0.01,
        )

    def test_Crane_7_22(self):
        air = ht.ThermState("air", P=Q_(19.3, u.psig), T=Q_(100, u.degF))
        pipe = ht.piping.Pipe(
            1 / 2, SCH=80, L=7.04 / 6.04 * 10 * u.ft
        )  # Adjust for exit K = 1, total K = 7.04
        dP = 19.3 * u.psi
        P_out = air.P - dP
        q_expected = 3762 * u.ft**3 / u.hr  # STD flow
        m_dot_expected = ht.to_mass_flow(q_expected, air)
        Re = ht.Re(air, m_dot_expected, pipe.ID, pipe.area)
        self.assertApproxEqual(7.04, pipe.K(Re), uncertainty=0.02)

        m_dot_isot = ht.piping.m_dot_isot(air, pipe, P_out=P_out)
        self.assertApproxEqual(m_dot_expected, m_dot_isot)

        m_dot_adiab = ht.piping.m_dot_adiab(air, pipe, P_out=P_out, state="static")
        Re = ht.Re(air, m_dot_adiab, pipe.ID, pipe.area)
        v = ht.piping.velocity(air, m_dot_adiab, pipe.area)
        M = ht.piping.Mach(air, v)
        K_lim = ht.piping.K_lim(M, air.gamma)
        self.assertApproxEqual(M, ht.piping.M_Klim(K_lim, air.gamma), uncertainty=1e-6)
        K_left = K_lim - pipe.K(Re)
        self.assertGreater(K_left, 0)
        M_end = ht.piping.M_Klim(K_left, air.gamma)
        self.assertGreater(M_end, M)
        P_static_end = ht.piping.P_from_M(air.P, M, M_end, air.gamma)
        self.assertApproxEqual(P_out, P_static_end, uncertainty=1e-6)

        dP_adiab = ht.piping.dP_adiab(m_dot_adiab, air, pipe, state="static")
        self.assertApproxEqual(dP, dP_adiab, uncertainty=1e-6)

    def test_Rennels_4_5(self):
        pipe = ht.piping.Pipe(4, SCH=40, L=100 * u.ft)
        fluid = ht.ThermState("nitrogen", P=100 * u.psi, T=530 * u.degR)
        P_out = 84.056 * u.psi
        m_dot_isot = ht.piping.m_dot_isot(fluid, pipe, P_out)
        self.assertApproxEqual(10, m_dot_isot.m_as(u.lb / u.s))

    def test_White_9_3(self):
        v = 240 * u.m / u.s
        T1 = 320 * u.K
        P1 = 170 * u.kPa
        T01 = 349 * u.K
        P01 = 230 * u.kPa
        fluid_static = ht.ThermState("air", P=P1, T=T1)
        area = 0.05 * u.m**2  # Assumed value
        M = ht.piping.Mach(fluid_static, v)
        M_exp = 0.67
        self.assertApproxEqual(M_exp, M, uncertainty=0.005)
        fluid_total = ht.ThermState("air", P=P01, T=T01)
        m_dot = v * area * fluid_static.Dmass
        M_total = ht.piping.Mach_total(fluid_total, m_dot, area)
        self.assertApproxEqual(M_exp, M_total, uncertainty=0.005)

    def test_White_9_4(self):
        fluid_static = ht.ThermState("air", P=500 * u.kPa, T=470 * u.K)
        area = 0.05 * u.m**2
        v = 180 * u.m / u.s
        m_dot = v * area * fluid_static.Dmass
        M = ht.piping.Mach(fluid_static, v)
        M_exp = 0.414
        self.assertApproxEqual(M_exp, M, uncertainty=0.005)
        P0 = 563 * u.kPa
        T0 = 486 * u.K
        fluid_total = ht.ThermState("air", P=P0, T=T0)
        M_total = ht.piping.Mach_total(fluid_total, m_dot, area)
        self.assertApproxEqual(M_exp, M_total, uncertainty=0.005)

    def test_Mach_total_low_mass_flux(self):
        fluid_total = ht.ThermState("air", P=200 * u.kPa, T=300 * u.K)
        area = 0.05 * u.m**2
        m_dot = 1e-9 * u.kg / u.s
        M_total = ht.piping.Mach_total(fluid_total, m_dot, area)
        self.assertGreater(M_total, 0)
        self.assertLess(M_total, 1e-6)

    def test_White_9_10(self):
        Ma1 = 0.1
        Ma2 = 0.5
        Ma3 = 1
        k = ht.AIR.gamma
        f = 0.024
        d = 2 * u.cm
        K_lim1 = ht.piping.K_lim(Ma1, k)
        L1 = K_lim1 * d / f
        K_lim2 = ht.piping.K_lim(Ma2, k)
        L2 = K_lim2 * d / f
        K_lim3 = ht.piping.K_lim(Ma3, k)
        L3 = K_lim3 * d / f
        self.assertApproxEqual(55 * u.m, L1 - L2, uncertainty=0.01)
        self.assertApproxEqual(0.9 * u.m, L2 - L3, uncertainty=0.02)

    def test_White_9_11(self):
        Ma1 = 0.1
        Ma2 = 0.5
        P1 = 600 * u.kPa
        T1 = 450 * u.K
        fluid = ht.ThermState("air", P=P1, T=T1)
        k = fluid.gamma
        P2 = ht.piping.P_from_M(P1, Ma1, Ma2, k)
        self.assertApproxEqual(117 * u.kPa, P2, uncertainty=0.01)
        P02 = ht.piping.P_total(P2, Ma2, k)
        self.assertApproxEqual(139 * u.kPa, P02, uncertainty=0.01)

    def test_White_9_12(self):
        fluid_total = ht.ThermState("air", P=200 * u.kPa, T=500 * u.K)
        pipe = ht.piping.Tube(3 * u.cm, L=15 * u.m)
        m_dot = 0.0961 * u.kg / u.s  # Based on static density from the source
        f = 0.02
        Ma = ht.piping.Mach_total(fluid_total, m_dot, pipe.area)
        K_lim = ht.piping.K_lim(Ma, fluid_total.gamma)
        Lstar = K_lim * pipe.ID / f
        self.assertApproxEqual(16.5 * u.m, Lstar)

    def test_Mach_total_recovers_known_ideal_gas_mach(self):
        k = 1.4
        M_expected = 0.75
        P_total = 500 * u.kPa
        T_total = 320 * u.K
        Z = 1
        molar_mass = 28.96546 * u.g / u.mol
        R = u.molar_gas_constant / molar_mass
        M_comp = ht.piping.M_complex(M_expected, k)
        T_static = T_total / M_comp
        P_static = P_total / M_comp ** (k / (k - 1))
        rho_static = P_static / (Z * R * T_static)
        speed_sound = (k * Z * R * T_static) ** 0.5
        area = pi * (3 * u.cm) ** 2 / 4
        m_dot = rho_static * M_expected * speed_sound * area

        fluid_total = MagicMock()
        fluid_total.gamma = k
        fluid_total.P = P_total
        fluid_total.T = T_total
        fluid_total.Z = Z
        fluid_total.molar_mass = molar_mass

        M = ht.piping.Mach_total(fluid_total, m_dot, area)
        self.assertApproxEqual(M_expected, M, uncertainty=0.005)

    def test_White_9_13(self):
        fluid_static = ht.ThermState("air", P=220 * u.kPa, T=300 * u.K)
        P_out = 140 * u.kPa
        pipe = ht.piping.Tube(1 * u.cm, wall=0 * u.m, L=1.2 * u.m)
        K = 0.025 * pipe.L / pipe.ID
        pipe.K = MagicMock(return_value=K)
        m_dot_adiab = ht.piping.m_dot_adiab(fluid_static, pipe, P_out, state="static")
        self.assertApproxEqual(0.0233 * u.kg / u.s, m_dot_adiab, uncertainty=0.001)

    def test_White_P_9_100(self):
        fluid = ht.ThermState("methane", T=Q_(68, u.degF), P=5 * u.bar + 101325 * u.Pa)
        P_out = 1 * u.bar + 101325 * u.Pa
        pipe = ht.piping.Pipe(6, L=31 * u.mile)
        K = 0.019 * pipe.L / pipe.ID
        pipe.K = MagicMock(return_value=K)
        m_dot_isot = ht.piping.m_dot_isot(fluid, pipe, P_out)
        self.assertApproxEqual(0.345 * u.kg / u.s, m_dot_isot)
        dP_isot = ht.piping.dP_isot(m_dot_isot, fluid, pipe)
        self.assertApproxEqual(fluid.P - P_out, dP_isot)

    def test_White_P_9_101(self):
        air = ht.ThermState("air", T=Q_(20, u.degC), P=102 * u.kPa)
        pipe = ht.piping.Tube(1 * u.cm, L=3 * u.m)
        P_out = 100 * u.kPa
        K = 0.028 * pipe.L / pipe.ID
        pipe.K = MagicMock(return_value=K)
        m_dot_incomp = ht.piping.m_dot_incomp(air, [pipe], P_out=P_out)
        m_dot_isot = ht.piping.m_dot_isot(air, pipe, P_out)
        self.assertApproxEqual(m_dot_incomp, m_dot_isot, uncertainty=0.01)
        m_dot_adiab = ht.piping.m_dot_adiab(air, pipe, P_out, state="static")
        self.assertApproxEqual(m_dot_incomp, m_dot_adiab, uncertainty=0.01)
        dP_incomp = ht.piping.dP_incomp(m_dot_incomp, air, [pipe])
        self.assertApproxEqual(air.P - P_out, dP_incomp, uncertainty=0.01)
        dP_isot = ht.piping.dP_isot(m_dot_isot, air, pipe)
        self.assertApproxEqual(air.P - P_out, dP_isot, uncertainty=0.01)
        dP_adiab = ctb.piping.dP_adiab(m_dot_adiab, air, pipe, state="static")
        self.assertApproxEqual(air.P - P_out, dP_adiab, uncertainty=0.01)

    @needs_two_phase_viscosity
    def test_dP_isot_accepts_two_phase_state_with_real_solution(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, Q=0.18)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)

        dP = ctb.piping.dP_isot(100 * u.g / u.s, fluid, pipe)

        self.assertApproxEqual(0.377 * u.bar, dP.to(u.bar), uncertainty=0.01)

    @needs_two_phase_viscosity
    def test_dP_isot_inverts_m_dot_isot_for_two_phase_state(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, Q=0.18)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)
        P_out = 1 * u.bar
        m_dot = ctb.piping.m_dot_isot(fluid, pipe, P_out)

        dP = ctb.piping.dP_isot(m_dot, fluid, pipe)

        self.assertApproxEqual(fluid.P - P_out, dP, uncertainty=1e-6)

    @needs_two_phase_viscosity
    def test_dP_isot_reports_choked_for_two_phase_state(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, Q=0.18)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)
        m_dot = 512 * u.g / u.s

        with self.assertRaisesRegex(ctb.piping.ChokedFlow, "No real outlet pressure"):
            ctb.piping.dP_isot(m_dot, fluid, pipe)

    def test_dP_isot_reports_choked_when_no_real_outlet_pressure(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, T=90 * u.K)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)
        m_dot = 512 * u.g / u.s

        with self.assertRaisesRegex(ctb.piping.ChokedFlow, "No real outlet pressure"):
            ctb.piping.dP_isot(m_dot, fluid, pipe)

    def test_dP_isot_zero_flow_returns_zero_pressure_drop(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, T=90 * u.K)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)

        self.assertEqual(0 * u.Pa, ctb.piping.dP_isot(0 * u.g / u.s, fluid, pipe))

    def test_dP_isot_rejects_negative_flow(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, T=90 * u.K)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)

        with self.assertRaisesRegex(ctb.piping.HydraulicError, "non-negative flow"):
            ctb.piping.dP_isot(-1 * u.g / u.s, fluid, pipe)

    def test_m_dot_isot_zero_pressure_drop_returns_zero_flow(self):
        fluid = ctb.ThermState("helium", P=ctb.P_NTP, T=ctb.T_NTP)
        pipe = ctb.piping.Tube(0.25 * u.inch, wall=0.035 * u.inch, L=11 * u.m)

        self.assertEqual(0 * u.g / u.s, ctb.piping.m_dot_isot(fluid, pipe))

    def test_m_dot_isot_rejects_higher_outlet_pressure(self):
        fluid = ctb.ThermState("helium", P=ctb.P_NTP, T=ctb.T_NTP)
        pipe = ctb.piping.Tube(0.25 * u.inch, wall=0.035 * u.inch, L=11 * u.m)

        with self.assertRaisesRegex(
            ctb.piping.HydraulicError, "Input pressure less than output"
        ):
            ctb.piping.m_dot_isot(fluid, pipe, P_out=2 * ctb.P_NTP)

    def test_Cengel_12_15(self):
        pipe = ctb.piping.Tube(3 * u.cm)
        fluid = ctb.ThermState("air", P=150 * u.kPa, T=300 * u.K)
        Ma1 = 0.4
        v1 = fluid.speed_sound * Ma1
        self.assertApproxEqual(139 * u.m / u.s, v1, uncertainty=0.001)
        Re1 = 2.637e5  # Differences in viscosity compared to the source
        f = ctb.piping.serghide(Re1, 0)
        self.assertApproxEqual(0.0148, f, uncertainty=0.01)
        K_lim = ctb.piping.K_lim(Ma1, fluid.gamma)
        L = K_lim * pipe.ID / f
        self.assertApproxEqual(4.68 * u.m, L, uncertainty=0.01)

    def test_M_from_K(self):
        # Numbers are for k = 1.4 (White, table B.3); k of this air is 1.388.
        # With the default 5 % the values 0.17 to 0.175 are not told apart.
        air = ht.ThermState("air", P=300 * u.kPa, T=500 * u.K)
        for M, K in (
            (0.225, 11),
            (0.2, 14.533),
            (0.15, 27.932),
            (0.17, 21.115),
            (0.175, 19.772),
            (0.1741, 20),
            (1, 0),
        ):
            with self.subTest(K=K):
                M_air = ht.piping.M_Klim(K, air.gamma)
                self.assertApproxEqual(M, M_air, uncertainty=0.005)
                self.assertApproxEqual(M, ht.piping.M_Klim(K, 1.4), uncertainty=1e-3)

    def test_M_from_large_K(self):
        air = ht.ThermState("air", P=300 * u.kPa, T=500 * u.K)
        M = 1e-8
        K_lim = ht.piping.K_lim(M, air.gamma)
        self.assertApproxEqual(M, ht.piping.M_Klim(K_lim, air.gamma), uncertainty=1e-6)

    def test_m_dot_adiab_brackets_low_pressure_drop(self):
        helium = ht.ThermState("helium", T=ctb.T_NTP, P=5 * u.bar)
        pipe = ht.piping.Pipe(4, SCH=10, L=100 * u.m)
        m_dot = ht.piping.m_dot_adiab(helium, pipe, P_out=4 * u.bar, state="static")
        # 0.8730 is the flow for which fanno_K gives the friction loss of the pipe
        self.assertApproxEqual(0.8730 * u.kg / u.s, m_dot, uncertainty=0.002)
        K = pipe.K(ht.Re(helium, m_dot, pipe.ID, pipe.area))
        K_used = fanno_K(helium, m_dot, pipe.area, 4 * u.bar)
        self.assertApproxEqual(K, K_used, uncertainty=0.005)

    def test_m_dot_adiab_returns_choked_flow_when_outlet_pressure_is_below_limit(self):
        air = ht.ThermState("air", T=300 * u.K, P=200 * u.kPa)
        pipe = ht.piping.Tube(1 * u.cm, L=1 * u.m)
        m_dot = ht.piping.m_dot_adiab(air, pipe, P_out=50 * u.kPa, state="static")
        dP = ht.piping.dP_adiab(m_dot, air, pipe, state="static")
        self.assertGreater(air.P - dP, 50 * u.kPa)
        # Choked flow is sonic at the outlet: P* / P1 of Fanno flow, White 9.7
        M1 = float(m_dot / (pipe.area * air.Dmass * air.speed_sound))
        k = float(air.gamma)
        P_sonic = air.P * M1 * ((2 + (k - 1) * M1**2) / (k + 1)) ** 0.5
        self.assertApproxEqual(P_sonic, air.P - dP, uncertainty=1e-3)

    def test_piping_req_thick(self):
        pipe = ctb.piping.Tube(1 * u.inch, wall=0.065 * u.inch)
        S = 16700 * u.psi
        E = 0.8
        W = 1
        Y = 0.4
        P_max = ctb.piping.pressure_rating(pipe, S=S, E=E, W=W, Y=Y)
        t_m = ctb.piping.pressure_req_thick(pipe, P_max, S=S, E=E, W=W, Y=Y)
        self.assertAlmostEqual(t_m, pipe.T)

    def test_direct_integration(self):
        fluid = ht.ThermState("helium", P=200 * u.psi, T=7 * u.K)
        self.assertApproxEqual(
            13920 * u.kg / (u.s * u.m**2),
            ht.piping.G_nozzle(fluid, P_out=1 * u.atm),
            uncertainty=0.01,
        )

    # TODO Add Crane examples: 4-20, 4-19, 4-18, 4-16, 4-12?, 4-10?

    def test_packed_bed(self):
        fluid = ht.ThermState("argon", T=Q_(80, u.degF), P=126.2 * u.psi)
        filter_shell = ht.piping.Pipe(12, SCH=10)
        filter_L = 3.33 * u.ft
        eps = 0.37  # filter void fraction
        m_dot = 419.5 * u.lb / u.hr
        x_ox = 0.00336 * u.ft  # oxygen filter particle size
        x_ms = 0.00666 * u.ft  # molsieve filter particle size

        ox_filter = ht.piping.PackedBed(filter_shell.ID, filter_L, x_ox, eps)
        ms_filter = ht.piping.PackedBed(filter_shell.ID, filter_L, x_ms, eps)
        # TODO use dP_incomp once it is simplified to only incompressible
        rho = fluid.Dmass
        mu = fluid.viscosity
        U_s_ox = m_dot / (ox_filter.area * rho)
        Re_s = U_s_ox * ox_filter.ID * rho / mu
        dP_ox = ht.piping.dP_Darcy(ox_filter.K(Re_s), rho, U_s_ox)
        self.assertApproxEqual(0.261 * u.psi, dP_ox, uncertainty=0.1)
        U_s_ms = m_dot / (ms_filter.area * rho)
        Re_s = U_s_ms * ms_filter.ID * rho / mu
        dP_ms = ht.piping.dP_Darcy(ms_filter.K(Re_s), rho, U_s_ms)
        self.assertApproxEqual(0.092 * u.psi, dP_ms, uncertainty=0.1)

    def test_dP_incomp(self):
        m_dot = 1 * u.kg / u.s
        fluid = ctb.AIR
        pipe = ctb.piping.Pipe(1 / 2, L=100 * u.m)
        # Execution below should not produce an error
        # despite process not being physical
        dP = ctb.piping.dP_incomp(m_dot, fluid, [pipe])
        # Darcy equation with the Colebrook friction factor
        D = (0.84 - 2 * 0.109) * u.inch
        area = pi * D**2 / 4
        Re = (m_dot * D / (area * fluid.viscosity)).m_as(u.dimensionless)
        f = colebrook(Re, float(0.0018 * u.inch / D))
        dP_exp = f * 100 * u.m / D * (m_dot / area) ** 2 / (2 * fluid.Dmass)
        self.assertApproxEqual(dP_exp.to(u.bar), dP, uncertainty=0.01)

    def test_reinforcement_area_H301(self):
        header = ctb.piping.Pipe(8, c=2.5 * u.mm)
        branch = ctb.piping.Pipe(4, c=2.5 * u.mm)
        P_des = 2068 * u.kPa
        S = 110 * u.MPa
        E = 1
        W = 1
        Y = 0.4
        self.assertAlmostEqual(header.T, 7.16 * u.mm, delta=0.005 * u.mm)
        self.assertAlmostEqual(branch.T, 5.27 * u.mm, delta=0.005 * u.mm)
        result = ctb.piping.calculate_branch_reinforcement(
            header, branch, P_des, S=S, E=E, W=W, Y=Y
        )
        tmh = ctb.piping.pressure_req_thick(header, P_des, S=S, E=E, W=W, Y=Y).to(u.mm)
        self.assertAlmostEqual(tmh - header.c, 2.04 * u.mm, delta=0.005 * u.mm)
        tmb = ctb.piping.pressure_req_thick(branch, P_des, S=S, E=E, W=W, Y=Y).to(u.mm)
        self.assertAlmostEqual(tmb - branch.c, 1.07 * u.mm, delta=0.005 * u.mm)
        A1, A2, A3, A4, d2, safe = result
        self.assertAlmostEqual(A1.to(u.mm**2), 222 * u.mm**2, delta=0.5 * u.mm**2)
        self.assertAlmostEqual(A2.to(u.mm**2), 285 * u.mm**2, delta=1 * u.mm**2)
        self.assertAlmostEqual(A3.to(u.mm**2), 24 * u.mm**2, delta=0.5 * u.mm**2)
        self.assertAlmostEqual(d2.to(u.mm), 108.8 * u.mm, delta=0.05 * u.mm)
        self.assertAlmostEqual(safe, True)

    def test_reinforcement_area_H313(self):
        header = ctb.piping.Pipe(16, SCH=40, c=0.1 * u.inch)
        branch = ctb.piping.Pipe(6, SCH=40, c=0.1 * u.inch)
        beta = 60 * u.deg
        Lr = 12 * u.inch
        Tr = 0.5 * u.inch
        P_des = Q_(500, u.psi)
        E = 1
        W = 1
        Y = 0.4
        S = 14.4 * u.kpsi
        self.assertAlmostEqual(header.T, 0.438 * u.inch, delta=0.001 * u.inch)
        self.assertAlmostEqual(branch.T, 0.245 * u.inch, delta=0.001 * u.inch)
        tmh = ctb.piping.pressure_req_thick(header, P_des, S=S, E=E, W=W, Y=Y).to(
            u.inch
        )
        self.assertAlmostEqual(tmh - header.c, 0.274 * u.inch, delta=0.001 * u.inch)
        tmb = ctb.piping.pressure_req_thick(branch, P_des, S=S, E=E, W=W, Y=Y).to(
            u.inch
        )
        self.assertAlmostEqual(tmb - header.c, 0.113 * u.inch, delta=0.001 * u.inch)
        result = ctb.piping.calculate_branch_reinforcement(
            header, branch, P_des, beta=beta, Tr=Tr, Lr=Lr, S=S, E=E, W=W, Y=Y
        )
        A1, A2, A3, A4, d2, safe = result
        self.assertAlmostEqual(
            A1.to(u.inch**2), 2.27 * u.inch**2, delta=0.01 * u.inch**2
        )
        self.assertAlmostEqual(
            A2.to(u.inch**2), 0.468 * u.inch**2, delta=0.005 * u.inch**2
        )
        self.assertAlmostEqual(
            A3.to(u.inch**2), 0.062 * u.inch**2, delta=0.001 * u.inch**2
        )
        self.assertAlmostEqual(
            A4.to(u.inch**2), 2.175 * u.inch**2, delta=0.001 * u.inch**2
        )
        self.assertTrue(safe)  # 0.468 + 0.062 + 2.175 > 2.27

    def test_piping_stored_energy(self):
        fluid = ctb.ThermState("nitrogen", P=100 * u.psi, T=ctb.T_NTP)
        short_pipe = ctb.piping.Pipe(1, L=2 * u.inch)
        exp_volume = pi * short_pipe.ID**2 / 4 * short_pipe.L
        self.assertAlmostEqual(
            ctb.stored_energy(fluid, exp_volume),
            ctb.piping.piping_stored_energy(fluid, [short_pipe]),
        )
        long_pipe = ctb.piping.Pipe(1, L=100 * u.ft)
        exp_volume = pi * long_pipe.ID**2 / 4 * 8 * long_pipe.ID
        self.assertAlmostEqual(
            ctb.stored_energy(fluid, exp_volume),
            ctb.piping.piping_stored_energy(fluid, [long_pipe]),
        )

    def test_Kv_Cv(self):
        """Kv = 0.865 Cv, from gal = 3.785412 l and psi = 6894.757 Pa."""
        factor = 3.785412e-3 * 60 / sqrt(6894.757 / 1e5)
        self.assertApproxEqual(0.865, factor, uncertainty=1e-3)
        for Cv in (1, 0.02, 350.0):
            Kv = ctb.piping.Cv_to_Kv(Cv)
            self.assertApproxEqual(factor * Cv, Kv, uncertainty=1e-5)
            Cv_converted = ctb.piping.Kv_to_Cv(Kv)
            self.assertApproxEqual(Cv, Cv_converted, uncertainty=1e-6)


class Tubestest(unittest.TestCase):
    def test_tube(self):
        tubes = [
            (1 * u.inch, 0 * u.inch, 0 * u.inch),
            (1 * u.inch, 1 * u.inch, 0 * u.inch),
            (2 * u.inch, 1 * u.inch, 1 * u.inch),
        ]
        for OD, wall, L in tubes:
            tube = ht.piping.Tube(OD, wall=wall, L=L)
            self.assertEqual(tube.OD, OD)
            self.assertEqual(tube.wall, wall)
            ID = OD - wall * 2
            self.assertEqual(tube.ID, ID)
            A = pi * ID**2 / 4
            self.assertEqual(tube.area, A)
            V = A * L
            self.assertEqual(tube.volume, V)

    def test_tube_eps_c_and_wall_tolerance(self):
        """Roughness, allowance and mill tolerance reach the attributes."""
        inch = u.inch
        tube = ht.piping.Tube(2 * inch, wall=0.2 * inch)
        self.assertAlmostEqual(0.175, tube.T.m_as(inch))  # 12.5 % off, ASTM A999
        self.assertEqual(0 * inch, tube.c)
        self.assertEqual(0.0018 * inch, tube.eps)
        tube = ht.piping.Tube(
            2 * inch, 0.2 * inch, c=0.03 * inch, wall_tol=0.01 * inch, eps=1e-4 * inch
        )
        self.assertAlmostEqual(0.19, tube.T.m_as(inch))
        self.assertEqual(0.03 * inch, tube.c)
        self.assertEqual(1e-4 * inch, tube.eps)

    def test_pipe_and_copper_tube_arguments(self):
        """Length, roughness and allowance are not dropped on the way."""
        kwargs = dict(L=3 * u.m, eps=1e-4 * u.inch)
        pipe = ht.piping.Pipe(1, c=0.03 * u.inch, **kwargs)
        self.assertEqual(0.03 * u.inch, pipe.c)
        for tube in (pipe, ht.piping.CopperTube(1, **kwargs)):
            self.assertEqual(3 * u.m, tube.L)
            self.assertEqual(1e-4 * u.inch, tube.eps)

    def test_fitting_allowance(self):
        """The allowance c reaches elbows and tees: it lowers their rating."""
        c = 0.03 * u.inch
        for fitting in (
            ht.piping.Elbow(1 * u.inch, 0.065 * u.inch, c=c),
            ht.piping.PipeElbow(1, c=c),
            ht.piping.Tee(1 * u.inch, 0.065 * u.inch, c=c),
            ht.piping.PipeTee(1, c=c),
        ):
            with self.subTest(fitting.type):
                self.assertEqual(c, fitting.c)

    def test_pipe(self):
        pipes = [
            (1, 10, 1.315 * u.inch, 0.109 * u.inch),
            (1, 40, 1.315 * u.inch, 0.133 * u.inch),
        ]
        for D, SCH, OD, wall in pipes:
            pipe = ht.piping.Pipe(D, SCH=SCH)
            self.assertEqual(pipe.OD, OD)
            self.assertEqual(pipe.wall, wall)
            ID = OD - wall * 2
            self.assertEqual(pipe.ID, ID)
            A = pi * ID**2 / 4
            self.assertEqual(pipe.area, A)
        with self.assertRaisesRegex(ht.piping.PipingError, "SCH 77 not available"):
            ht.piping.Pipe(1, SCH=77)

    def test_CopperTube(self):
        copper_tube = ht.piping.CopperTube(1)
        OD = 1.125 * u.inch
        wall = 0.065 * u.inch
        self.assertEqual(copper_tube.OD, OD)
        self.assertEqual(copper_tube.wall, wall)
        ID = OD - wall * 2
        self.assertEqual(copper_tube.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(copper_tube.area, A)

    def test_CorrugatedPipe(self):
        OD = 1 * u.inch
        corr_pipe = ht.piping.CorrugatedPipe(OD)
        self.assertEqual(corr_pipe.OD, OD)
        wall = 0 * u.inch
        self.assertEqual(corr_pipe.wall, wall)
        ID = OD - wall * 2
        self.assertEqual(corr_pipe.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(corr_pipe.area, A)

    def test_Elbow(self):
        OD = 1 * u.inch
        wall = 0.049 * u.inch
        R_D = 1.5
        N = 1
        angle = 90 * u.degrees
        elbow = ht.piping.Elbow(OD, wall=wall, R_D=R_D, N=N, angle=angle)
        self.assertEqual(elbow.OD, OD)
        self.assertEqual(elbow.wall, wall)
        ID = OD - wall * 2
        self.assertEqual(elbow.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(elbow.area, A)
        L = R_D * ID * angle.m_as(u.degree) / 180 * pi
        self.assertEqual(elbow.L, L)
        V = A * L
        self.assertEqual(elbow.volume, V)

    def test_PipeElbow(self):
        D_nom = 1
        SCH = 10
        OD = 1.315 * u.inch
        wall = 0.109 * u.inch

        R_D = 1.5
        N = 1
        angle = 90 * u.degrees
        elbow = ht.piping.PipeElbow(D_nom, SCH, R_D=R_D, N=N, angle=angle)
        self.assertEqual(elbow.OD, OD)
        self.assertEqual(elbow.wall, wall)
        ID = OD - wall * 2
        self.assertEqual(elbow.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(elbow.area, A)
        L = R_D * ID * angle
        self.assertEqual(elbow.L, L)
        V = A * L
        self.assertEqual(elbow.volume, V)

    def test_Entrance(self):
        ID = 1 * u.inch
        K = 0.78
        entrance = ht.piping.Entrance(ID, K=K)
        self.assertEqual(entrance.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(entrance.area, A)
        L = 0 * u.inch
        self.assertEqual(entrance.L, L)
        V = A * L
        self.assertEqual(entrance.volume, V)
        self.assertEqual(entrance.K(), K)

    def test_Exit(self):
        ID = 1 * u.inch
        exit_ = ht.piping.Exit(ID)
        self.assertEqual(exit_.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(exit_.area, A)
        L = 0 * u.inch
        self.assertEqual(exit_.L, L)
        V = A * L
        self.assertEqual(exit_.volume, V)
        self.assertEqual(exit_.K(), 1)

    def test_Orifice(self):
        ID = 1 * u.inch
        orifice = ht.piping.Orifice(ID)
        self.assertEqual(orifice.ID, ID)
        A = pi * ID**2 / 4
        self.assertEqual(orifice.area, A)
        L = 0 * u.inch
        self.assertEqual(orifice.L, L)
        V = A * L
        self.assertEqual(orifice.volume, V)
        self.assertEqual(orifice.K(), 1 / 0.61**2)


class TestContraction(unittest.TestCase):
    """Unit tests for the Contraction class."""

    def test_contraction_basic_properties(self):
        """Test basic contraction creation and properties."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch)

        self.assertEqual(c.beta, 0.5)
        self.assertEqual(c.theta, 180 * u.deg)
        self.assertEqual(c.ID, 2 * u.inch)
        self.assertEqual(c.ID1, 4 * u.inch)
        self.assertEqual(c.ID2, 2 * u.inch)
        self.assertEqual(c.type, "Contraction")
        self.assertIsNone(c.OD)

    def test_contraction_gradual_30_degrees(self):
        """Test gradual contraction with 30° angle."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 30 * u.deg)
        K = c.K()

        # Expected K ≈ 0.8 * sin(15°) * (1-0.25) ≈ 0.155
        expected_K = 0.8 * sin(15 * u.deg) * (1 - 0.5**2)
        self.assertAlmostEqual(K, expected_K, places=4)
        self.assertTrue(0.15 < K < 0.16)

    def test_contraction_gradual_45_degrees(self):
        """Test gradual contraction at 45° boundary."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 45 * u.deg)
        K = c.K()

        # Should use first formula: K = 0.8 * sin(22.5°) * (1-0.25)
        expected_K = 0.8 * sin(22.5 * u.deg) * (1 - 0.5**2)
        self.assertAlmostEqual(K, expected_K, places=4)

    def test_contraction_sudden_180_degrees(self):
        """Test sudden contraction (180°)."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch)
        K = c.K()

        # Expected K = 0.5 * (1-0.25) * sqrt(sin(90°)) = 0.375
        expected_K = 0.5 * (1 - 0.5**2) * sqrt(sin(90 * u.deg))
        self.assertAlmostEqual(K, expected_K, places=6)
        self.assertAlmostEqual(K, 0.375, places=6)

    def test_contraction_90_degrees(self):
        """Test contraction with 90° angle."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 90 * u.deg)
        K = c.K()

        # Should use second formula: K = 0.5 * (1-0.25) * sqrt(sin(45°))
        expected_K = 0.5 * (1 - 0.5**2) * sqrt(sin(45 * u.deg))
        self.assertAlmostEqual(K, expected_K, places=4)

    def test_contraction_different_diameter_ratio(self):
        """Test contraction with different diameter ratio."""
        c = ctb.piping.Contraction(6 * u.inch, 3 * u.inch, 60 * u.deg)
        K = c.K()

        beta = 3.0 / 6.0  # 0.5
        expected_K = 0.5 * (1 - beta**2) * sqrt(sin(30 * u.deg))
        self.assertAlmostEqual(K, expected_K, places=4)
        self.assertEqual(c.beta, 0.5)

    def test_contraction_small_diameter_ratio(self):
        """Test contraction with small diameter ratio (large contraction)."""
        c = ctb.piping.Contraction(10 * u.inch, 2 * u.inch, 120 * u.deg)
        K = c.K()

        beta = 2.0 / 10.0  # 0.2
        expected_K = 0.5 * (1 - beta**2) * sqrt(sin(60 * u.deg))
        self.assertAlmostEqual(K, expected_K, places=4)
        self.assertEqual(c.beta, 0.2)

    def test_contraction_validation_wrong_direction(self):
        """Test input validation - ID1 must be greater than ID2."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.Contraction(2 * u.inch, 4 * u.inch)

        self.assertIn("ID1", str(context.exception))
        self.assertIn("greater than ID2", str(context.exception))

    def test_contraction_validation_equal_diameters(self):
        """Test input validation - equal diameters not allowed."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.Contraction(4 * u.inch, 4 * u.inch)

        self.assertIn("greater than ID2", str(context.exception))

    def test_contraction_validation_zero_angle(self):
        """Test input validation - zero angle not allowed."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 0 * u.deg)

        self.assertIn("angle must be in range", str(context.exception))

    def test_contraction_validation_negative_angle(self):
        """Test input validation - negative angle not allowed."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.Contraction(4 * u.inch, 2 * u.inch, -30 * u.deg)

        self.assertIn("angle must be in range", str(context.exception))

    def test_contraction_validation_excessive_angle(self):
        """Test input validation - angle > 180° not allowed."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 200 * u.deg)

        self.assertIn("angle must be in range", str(context.exception))

    def test_contraction_K_with_reynolds_warning(self):
        """Reynolds number is accepted; the Crane value 0.375 stays."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch)

        K = c.K(Re=10000)
        self.assertIsInstance(K, float)
        self.assertAlmostEqual(K, 0.375, places=6)

    def test_contraction_length_calculation(self):
        """Test axial length calculation."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 60 * u.deg)

        # L = |ID1 - ID2| / (2 * tan(theta/2))
        expected_L = abs(4 - 2) / (2 * tan(30 * u.deg))

        self.assertAlmostEqual(c.L.to(u.inch).magnitude, expected_L, places=4)

    def test_contraction_volume_calculation(self):
        """Test internal volume calculation."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 90 * u.deg)

        # Volume should be positive and reasonable for a truncated cone
        self.assertGreater(c.volume.to(u.inch**3).magnitude, 0)

        # Volume of truncated cone: V = π*L/3 * (r1² + r1*r2 + r2²)
        r1 = 2.0  # radius in inches
        r2 = 1.0  # radius in inches
        L = c.L.to(u.inch).magnitude
        expected_volume = pi * L / 3 * (r1**2 + r1 * r2 + r2**2)

        self.assertAlmostEqual(
            c.volume.to(u.inch**3).magnitude, expected_volume, places=4
        )

    def test_contraction_area_property(self):
        """Test area property returns downstream area."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch)

        # Area should be based on downstream (smaller) diameter
        expected_area = pi * (1.0) ** 2 * u.inch**2  # radius = 1 inch
        self.assertAlmostEqual(
            c.area.to(u.inch**2).magnitude,
            expected_area.to(u.inch**2).magnitude,
            places=4,
        )

    def test_contraction_str_representation(self):
        """Test string representation."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 60 * u.deg)
        str_repr = str(c)

        self.assertIn("Contraction", str_repr)
        self.assertIn("60", str_repr)
        self.assertIn("4.000", str_repr)
        self.assertIn("2.000", str_repr)

    def test_contraction_repr_representation(self):
        """Test detailed representation."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 60 * u.deg)
        repr_str = repr(c)

        self.assertIn("Contraction(", repr_str)
        self.assertIn("ID1=", repr_str)
        self.assertIn("ID2=", repr_str)
        self.assertIn("theta=", repr_str)

    def test_contraction_edge_case_very_small_angle(self):
        """Test contraction with very small angle."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 1 * u.deg)
        K = c.K()

        # Should use first formula and give very small K value
        self.assertGreater(K, 0)
        self.assertLess(K, 0.01)  # Very gradual contraction

    def test_contraction_edge_case_nearly_sudden(self):
        """Test contraction with angle just under 180°."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 179 * u.deg)
        K = c.K()

        # Should be very close to sudden contraction value
        sudden_c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch, 180 * u.deg)
        sudden_K = sudden_c.K()

        self.assertAlmostEqual(K, sudden_K, places=3)


class TestDPDarcy(unittest.TestCase):
    """Unit tests for dP_Darcy function."""

    def test_basic_calculation(self):
        """Test basic pressure drop calculation."""
        K = 0.9  # 90° elbow
        rho = 1000 * u.kg / u.m**3  # Water density
        w = 2.0 * u.m / u.s  # Flow velocity

        dp = ctb.piping.dP_Darcy(K, rho, w)

        # Expected: K * rho * w^2 / 2 = 0.9 * 1000 * 4 / 2 = 1800 Pa
        expected_pa = 1800 * u.Pa

        self.assertAlmostEqual(dp.m_as(u.Pa), expected_pa.m_as(u.Pa), places=5)

    def test_zero_velocity(self):
        """Test with zero velocity should give zero pressure drop."""
        dp = ctb.piping.dP_Darcy(0.9, 1000 * u.kg / u.m**3, 0 * u.m / u.s)
        self.assertEqual(dp.magnitude, 0.0)

    def test_zero_K_coefficient(self):
        """Test with zero K coefficient should give zero pressure drop."""
        dp = ctb.piping.dP_Darcy(0.0, 1000 * u.kg / u.m**3, 2 * u.m / u.s)
        self.assertEqual(dp.magnitude, 0.0)

    def test_liquid_nitrogen_example(self):
        """Test with liquid nitrogen properties."""
        K = 0.375  # Sudden contraction 4" to 2"
        rho = 808 * u.kg / u.m**3  # Liquid nitrogen
        w = 1.5 * u.m / u.s

        dp = ctb.piping.dP_Darcy(K, rho, w)

        self.assertAlmostEqual(dp.m_as(u.psi), 0.0494397, places=5)

    def test_high_velocity_flow(self):
        """Test with high velocity flow (quadratic relationship)."""
        K = 1.0
        rho = 1000 * u.kg / u.m**3
        w1 = 1 * u.m / u.s
        w2 = 2 * u.m / u.s  # Double velocity

        dp1 = ctb.piping.dP_Darcy(K, rho, w1)
        dp2 = ctb.piping.dP_Darcy(K, rho, w2)

        # Pressure drop should be 4x for 2x velocity (quadratic)
        ratio = float(dp2 / dp1)
        self.assertAlmostEqual(ratio, 4.0, places=2)

    def test_validation_negative_K(self):
        """Test validation of negative K coefficient."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.dP_Darcy(-0.5, 1000 * u.kg / u.m**3, 2 * u.m / u.s)

        self.assertIn("non-negative", str(context.exception))

    def test_validation_negative_density(self):
        """Test validation of negative density."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.dP_Darcy(0.9, -1000 * u.kg / u.m**3, 2 * u.m / u.s)

        self.assertIn("positive", str(context.exception))

    def test_validation_zero_density(self):
        """Test validation of zero density."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.dP_Darcy(0.9, 0 * u.kg / u.m**3, 2 * u.m / u.s)

        self.assertIn("positive", str(context.exception))

    def test_validation_negative_velocity(self):
        """Test validation of negative velocity."""
        with self.assertRaises(ValueError) as context:
            ctb.piping.dP_Darcy(0.9, 1000 * u.kg / u.m**3, -2 * u.m / u.s)

        self.assertIn("non-negative", str(context.exception))

    def test_multiple_fittings_additive(self):
        """Test that K values are additive for multiple fittings."""
        # Individual fittings
        K1, K2, K3 = 0.5, 0.9, 0.15  # entrance, elbow, valve
        rho = 1000 * u.kg / u.m**3
        w = 2 * u.m / u.s

        dp1 = ctb.piping.dP_Darcy(K1, rho, w)
        dp2 = ctb.piping.dP_Darcy(K2, rho, w)
        dp3 = ctb.piping.dP_Darcy(K3, rho, w)

        # Combined fitting
        K_total = K1 + K2 + K3
        dp_total = ctb.piping.dP_Darcy(K_total, rho, w)

        # Total should equal sum of individuals
        dp_sum = dp1 + dp2 + dp3
        self.assertAlmostEqual(dp_total.magnitude, dp_sum.magnitude, places=6)


class TableIntegrityTest(unittest.TestCase):
    def test_nps_table_has_required_fields(self):
        for nominal_size, row in ctb.piping.NPS_table.items():
            self.assertIn("OD", row, nominal_size)
            self.assertGreater(row["OD"], 0 * u.inch)
            self.assertGreater(len(row), 1, nominal_size)
            for schedule, wall in row.items():
                self.assertGreater(wall, 0 * u.inch, (nominal_size, schedule))
                if schedule not in {"OD", "DN"}:
                    self.assertGreater(
                        row["OD"],
                        2 * wall,
                        (nominal_size, schedule, row["OD"], wall),
                    )

    def test_copper_table_has_required_fields(self):
        for nominal_size, row in ctb.piping.COPPER_TABLE.items():
            self.assertIn("OD", row, nominal_size)
            self.assertGreater(row["OD"], 0 * u.inch)
            self.assertGreater(len(row), 1, nominal_size)
            for type_name, wall in row.items():
                self.assertGreater(wall, 0 * u.inch, (nominal_size, type_name))
                if type_name != "OD":
                    self.assertGreater(
                        row["OD"],
                        2 * wall,
                        (nominal_size, type_name, row["OD"], wall),
                    )


class PipeSizeTest(ApproxTestCase):
    """Dimension tables against published sizes."""

    def test_steel_pipe_dimensions(self):
        """OD and wall in inches from ASME B36.10M and B36.19M."""
        for NPS, SCH, OD, wall in (
            (0.5, 40, 0.840, 0.109),
            (0.5, 80, 0.840, 0.147),
            (1, 5, 1.315, 0.065),
            (1, 10, 1.315, 0.109),
            (2, 40, 2.375, 0.154),
            (2, 80, 2.375, 0.218),
            (3, 40, 3.500, 0.216),
            (4, 10, 4.500, 0.120),
            (4, 40, 4.500, 0.237),
            (6, 40, 6.625, 0.280),
            (8, 10, 8.625, 0.148),
            (8, 80, 8.625, 0.500),
            (10, 40, 10.750, 0.365),
            (12, 10, 12.750, 0.180),
            (16, 40, 16.000, 0.500),
            (24, 40, 24.000, 0.688),
        ):
            with self.subTest(NPS=NPS, SCH=SCH):
                pipe = ht.piping.Pipe(NPS, SCH=SCH)
                self.assertApproxEqual(OD * u.inch, pipe.OD, uncertainty=1e-6)
                self.assertApproxEqual(wall * u.inch, pipe.wall, uncertainty=1e-6)

    @known_defect("PIP-34")
    def test_NPS_12_SCH_40_wall(self):
        """ASME B36.10M: 0.406 in; 0.375 in is the STD (and 40S) wall."""
        wall = ht.piping.Pipe(12, SCH=40).wall
        self.assertApproxEqual(0.406 * u.inch, wall, uncertainty=1e-3)

    def test_heavier_schedule_has_thicker_wall(self):
        """Holds for schedule numbers; names such as STD are left out."""
        for NPS, row in ht.piping.NPS_table.items():
            walls = [row[SCH] for SCH in sorted(k for k in row if isinstance(k, int))]
            self.assertEqual(sorted(walls), walls, NPS)
            self.assertEqual(len(set(walls)), len(walls), NPS)

    def test_copper_tube_dimensions(self):
        """ASTM B88: OD is nominal + 1/8 in; walls in inches for K, L, M."""
        for D_nom, row in ht.piping.COPPER_TABLE.items():
            self.assertApproxEqual((D_nom + 0.125) * u.inch, row["OD"], 1e-6)
        for D_nom, type_, wall in (
            (0.5, "K", 0.049),
            (0.5, "L", 0.040),
            (0.5, "M", 0.028),
            (1, "L", 0.050),
            (2, "K", 0.083),
            (2, "M", 0.058),
            (4, "L", 0.110),
        ):
            with self.subTest(D_nom=D_nom, type_=type_):
                tube = ht.piping.CopperTube(D_nom, type_)
                self.assertApproxEqual(wall * u.inch, tube.wall, uncertainty=1e-6)

    def test_nominal_size_in_inches(self):
        """A size with the unit inch is the same as a plain number."""
        self.assertEqual(ht.piping.Pipe(2).OD, ht.piping.Pipe(2 * u.inch).OD)
        tube = ht.piping.CopperTube(2 * u.inch, "L")
        self.assertEqual(ht.piping.CopperTube(2, "L").wall, tube.wall)

    @known_defect("PIP-7")
    def test_pipe_size_in_mm_is_not_read_as_inches(self):
        """20 mm may be refused or read as DN 20, but it is not NPS 20."""
        try:
            pipe = ht.piping.Pipe(20 * u.mm)
        except (ht.piping.PipingError, LookupError, TypeError, ValueError):
            return
        self.assertLess(pipe.OD, 2 * u.inch)

    @known_defect("PIP-7")
    def test_copper_size_in_mm_is_not_read_as_inches(self):
        """10 mm may be refused or matched, but it is not a 10 inch tube."""
        try:
            tube = ht.piping.CopperTube(10 * u.mm)
        except (ht.piping.PipingError, LookupError, TypeError, ValueError):
            return
        self.assertLess(tube.OD, 1 * u.inch)

    @known_defect("PIP-31")
    def test_zero_wall_tolerance(self):
        """A measured wall has no mill tolerance: minimum equals nominal."""
        tube = ht.piping.Tube(1 * u.inch, wall=0.065 * u.inch, wall_tol=0 * u.inch)
        self.assertApproxEqual(0.065 * u.inch, tube.T, uncertainty=1e-6)

    def test_bad_tables_are_refused(self):
        inch = u.inch
        good = {1: {"OD": 1.3 * inch, 40: 0.1 * inch}}
        ht.piping._validate_table("NPS_table.yaml", good)
        for name, table in (
            ("empty", {}),
            ("no OD", {1: {40: 0.1 * inch}}),
            ("negative OD", {1: {"OD": -1.3 * inch, 40: 0.1 * inch}}),
            ("no wall", {1: {"OD": 1.3 * inch}}),
            ("zero wall", {1: {"OD": 1.3 * inch, 40: 0 * inch}}),
            ("wall above radius", {1: {"OD": 1.3 * inch, 40: 0.7 * inch}}),
        ):
            with self.subTest(name), self.assertRaises(ht.piping.PipingError):
                ht.piping._validate_table("NPS_table.yaml", table)


class FrictionFactorTest(ApproxTestCase):
    def test_laminar(self):
        """Hagen-Poiseuille: 64 / Re for either method."""
        for method in ("churchill", "serghide"):
            f = ht.piping.f_Darcy(1600, 0.001, method=method)
            self.assertApproxEqual(0.04, f, uncertainty=1e-6)
        # The Churchill formula itself joins the laminar line as well
        self.assertApproxEqual(0.04, ht.piping.churchill(1600, 0.001), uncertainty=1e-3)

    def test_turbulent_matches_colebrook(self):
        """Both formulas approximate the Colebrook equation, solved here."""
        for Re in (4e3, 1e4, 1e5, 1e6, 1e7):
            for eps_r in (1e-5, 1e-4, 1e-3, 1e-2):
                f = colebrook(Re, eps_r)
                with self.subTest(Re=Re, eps_r=eps_r):
                    f_ch = ht.piping.f_Darcy(Re, eps_r)
                    self.assertApproxEqual(f, f_ch, uncertainty=0.015)
                    f_ser = ht.piping.f_Darcy(Re, eps_r, method="serghide")
                    self.assertApproxEqual(f, f_ser, uncertainty=1e-4)

    def test_fully_turbulent_factor(self):
        """f_T of clean steel pipe, table on page A-26 of Crane TP-410."""
        for NPS, f_T in ((0.5, 0.026), (2, 0.019), (4, 0.016), (6, 0.015), (8, 0.014)):
            with self.subTest(NPS=NPS):
                pipe = ht.piping.Pipe(NPS)
                self.assertApproxEqual(f_T, pipe.f_T(), uncertainty=0.03)

    @known_defect("PIP-31")
    def test_unknown_method_is_refused(self):
        with self.assertRaises(ValueError):
            ht.piping.f_Darcy(1e5, 0.001, method="moody")


class LossCoefficientTest(ApproxTestCase):
    def test_tube(self):
        """K = f L / D; laminar: 64 / 1000 * 100 = 6.4."""
        tube = ht.piping.Tube(1.2 * u.cm, wall=1 * u.mm, L=1 * u.m)
        self.assertApproxEqual(6.4, tube.K(1000), uncertainty=1e-6)

    def test_corrugated_pipe(self):
        """2.6 times the smooth pipe: value chosen in the package, no source given."""
        hose = ht.piping.CorrugatedPipe(1 * u.cm, L=1 * u.m)
        self.assertApproxEqual(2.6 * 6.4, hose.K(1000), uncertainty=1e-6)

    def test_corrugated_pipe_has_no_pressure_design(self):
        """Wall is not known for a corrugated hose, so no number is given."""
        hose = ht.piping.CorrugatedPipe(1 * u.inch)
        with self.assertRaises(NotImplementedError):
            hose.pressure_design_thick()
        with self.assertRaises(NotImplementedError):
            hose.branch_reinforcement()

    def test_sharp_entrance_default(self):
        """Crane TP-410 A-30: 0.5 for a flush sharp-edged entrance."""
        self.assertEqual(0.5, ht.piping.Entrance(1 * u.inch).K())

    def test_orifice_flow(self):
        """m_dot = Cd A sqrt(2 rho dP), Cd = 0.61 sharp and 0.73 conic."""
        rho, dP = 1.2 * u.kg / u.m**3, 10 * u.mbar
        for orifice, Cd in (
            (ht.piping.Orifice(0.5 * u.inch), 0.61),
            (ht.piping.ConicOrifice(1, 0.5 * u.inch), 0.73),
            (ht.piping.ConicOrifice(0.5, 0.5 * u.inch), 0.61),  # package assumption
        ):
            with self.subTest(str(orifice)):
                A = pi * (0.5 * u.inch) ** 2 / 4
                m_dot = Cd * A * (2 * rho * dP) ** 0.5
                w = m_dot / (rho * orifice.area)
                dP_calc = ht.piping.dP_Darcy(orifice.K(), rho, w)
                self.assertApproxEqual(dP, dP_calc, uncertainty=1e-6)

    def test_annulus_geometry(self):
        """Area and hydraulic diameter 4 A / wetted perimeter, by hand."""
        annulus = ht.piping.Annulus(5 * u.cm, 3 * u.cm, L=2 * u.m)
        A = 4 * pi * u.cm**2
        self.assertApproxEqual(A, annulus.area, uncertainty=1e-6)
        self.assertApproxEqual(A * 200 * u.cm, annulus.volume, uncertainty=1e-6)
        D_h = 4 * A / (pi * 8 * u.cm)
        self.assertApproxEqual(D_h, annulus.ID, uncertainty=1e-6)

    def test_annulus_turbulent(self):
        """K = f L / D_h with the Colebrook friction factor."""
        annulus = ht.piping.Annulus(5 * u.cm, 3 * u.cm, L=2 * u.m)
        f = colebrook(1e5, float(0.0018 * u.inch / (2 * u.cm)))
        self.assertApproxEqual(f * 100, annulus.K(1e5), uncertainty=0.015)

    @known_defect("PIP-24")
    def test_annulus_laminar(self):
        """f Re = 95.25 for diameter ratio 0.5, exact laminar solution (White 6.6).

        64 (a - b)**2 (a**2 - b**2) / (a**4 - b**4 - (a**2 - b**2)**2 / ln(a / b));
        table 6.3 of White has 94.71 at 0.4 and 95.59 at 0.6.
        """
        annulus = ht.piping.Annulus(4 * u.cm, 2 * u.cm, L=2 * u.m)
        self.assertApproxEqual(95.25 / 1000 * 100, annulus.K(1000), uncertainty=0.01)

    def test_packed_bed(self):
        """Ergun equation in its usual form, 150 / Re and 1.75 terms."""
        D, L, d, eps = 0.3 * u.m, 1 * u.m, 3 * u.mm, 0.4
        rho, mu = 5 * u.kg / u.m**3, 2e-5 * u.Pa * u.s
        bed = ht.piping.PackedBed(D, L, d, eps)
        for U in (0.02 * u.m / u.s, 2 * u.m / u.s):  # laminar, turbulent
            with self.subTest(U=U):
                dP = L * (
                    150 * mu * U * (1 - eps) ** 2 / (eps**3 * d**2)
                    + 1.75 * rho * U**2 * (1 - eps) / (eps**3 * d)
                )
                K = bed.K(rho * U * D / mu)
                dP_calc = ht.piping.dP_Darcy(K, rho, U)
                self.assertApproxEqual(dP.to(u.mbar), dP_calc, uncertainty=1e-6)

    def test_enlargement(self):
        """Momentum balance (Borda-Carnot): K = (1 - A1 / A2)**2."""
        sudden = ht.piping.Enlargement(2 * u.inch, 4 * u.inch)
        self.assertApproxEqual(0.75**2, sudden.K(), uncertainty=1e-6)
        self.assertApproxEqual(pi * u.inch**2, sudden.area, uncertainty=1e-6)
        # Crane TP-410 A-26: 2.6 sin(theta / 2) (1 - beta**2)**2, 20 deg cone
        cone = ht.piping.Enlargement(2 * u.inch, 4 * u.inch, 20 * u.deg)
        self.assertApproxEqual(2.6 * 0.173648 * 0.5625, cone.K(), uncertainty=1e-5)

    def test_enlargement_refuses_bad_input(self):
        with self.assertRaises(ValueError):
            ht.piping.Enlargement(4 * u.inch, 2 * u.inch)
        for angle in (0, -10, 181):
            with self.subTest(angle=angle), self.assertRaises(ValueError):
                ht.piping.Enlargement(2 * u.inch, 4 * u.inch, angle * u.deg)

    @known_defect("PIP-37")
    def test_enlargement_repr(self):
        enlargement = ht.piping.Enlargement(2 * u.inch, 4 * u.inch)
        self.assertIn("Enlargement", repr(enlargement))

    def test_series_loss_is_sum_of_elements(self):
        """Each K is moved to the first area with (A0 / A)**2 and added."""
        inch = u.inch
        f_T = 1 / (4 * log10(0.0018 / 3.7) ** 2)  # 1 inch bore, Crane TP-410
        elements = (
            (ht.piping.Entrance(1 * inch), 0.5),
            (ht.piping.Exit(2 * inch), 1 / 2**4),
            (ht.piping.Orifice(1 * inch), 1 / 0.61**2),
            (ht.piping.ConicOrifice(1, 0.75 * inch), (4 / 3) ** 4 / 0.73**2),
            (ht.piping.Tee(1 * inch, N=2), 2 * 20 * f_T),
            (ht.piping.Valve(1 * inch, 20), 890.4 / 20**2),
            (ht.piping.Contraction(1 * inch, 0.5 * inch), 0.375 * 2**4),
            (ht.piping.Enlargement(0.5 * inch, 1 * inch), 0.75**2 * 2**4),
        )
        K_exp = sum(K for _, K in elements)
        piping = [element for element, _ in elements]
        K, area = ht.piping.K_piping(10 * u.g / u.s, ht.AIR, piping)
        self.assertApproxEqual(K_exp, K, uncertainty=1e-3)
        self.assertApproxEqual(pi / 4 * inch**2, area, uncertainty=1e-6)

    def test_two_bores_in_laminar_flow(self):
        """Hagen-Poiseuille: dP = 128 mu L m_dot / (pi rho D**4) for each tube."""
        water = ht.ThermState("water", P=2 * u.bar, T=300 * u.K)
        m_dot = 5 * u.g / u.s  # Re = 370 and 750
        sizes = ((2 * u.cm, 10 * u.m), (1 * u.cm, 5 * u.m))
        dP_exp = sum(
            (128 * water.viscosity * L * m_dot / (pi * water.Dmass * D**4)).m_as(u.Pa)
            for D, L in sizes
        )
        for order in (1, -1):
            piping = [ht.piping.Tube(D, L=L) for D, L in sizes[::order]]
            dP = ht.piping.dP_incomp(m_dot, water, piping)
            self.assertApproxEqual(dP_exp * u.Pa, dP, uncertainty=1e-6)

    def test_empty_piping_is_refused(self):
        with self.assertRaises(IndexError):
            ht.piping.K_piping(10 * u.g / u.s, ht.AIR, [])

    def test_text_names_the_element(self):
        for element, name in (
            (ht.piping.Tube(1 * u.inch), "Tube"),
            (ht.piping.Pipe(1), "NPS pipe"),
            (ht.piping.CopperTube(1, "L"), "Type L"),
            (ht.piping.CorrugatedPipe(1 * u.inch), "Corrugated"),
            (ht.piping.Entrance(1 * u.inch), "Entrance"),
            (ht.piping.Exit(1 * u.inch), "Exit"),
            (ht.piping.Orifice(1 * u.inch), "Orifice"),
            (ht.piping.ConicOrifice(1, 0.5 * u.inch), "Conic orifice"),
            (ht.piping.Annulus(2 * u.inch, 1 * u.inch), "Annulus"),
            (ht.piping.Elbow(1 * u.inch, N=3), "3x Tube elbow"),
            (ht.piping.PipeElbow(1, N=3), "3x NPS elbow"),
            (ht.piping.Tee(1 * u.inch), "Tube tee"),
            (ht.piping.PipeTee(1), "NPS tee"),
            (ht.piping.Valve(1 * u.inch, 2), "Valve"),
            (ht.piping.Enlargement(1 * u.inch, 2 * u.inch), "Enlargement"),
            (ht.piping.PackedBed(1 * u.m, 1 * u.m, 1 * u.mm, 0.4), "Packed bed"),
        ):
            self.assertIn(name, str(element))
        self.assertIn("branch", ht.piping.PipeTee(1, direction="branch").info())


class ElbowTeeTest(ApproxTestCase):
    """Elbow: Idelchik, diagram 6-1. Tee: Crane TP-410, A-29."""

    @staticmethod
    def local_loss(R_D=1.5, angle=90 * u.deg):
        """Local loss of a smooth elbow at high Re, without wall friction."""
        elbow = ht.piping.Elbow(1 * u.inch, R_D=R_D, angle=angle)
        elbow.eps = 1e-6 * u.inch
        L_D = R_D * angle.m_as(u.radian)
        return float(elbow.K(1e6)) - colebrook(1e6, 1e-6) * L_D

    def test_elbow_bend_radius(self):
        """Table of B1 for R/D of 1 and above."""
        for R_D, B1 in ((1, 0.21), (1.5, 0.17), (2, 0.15)):
            with self.subTest(R_D=R_D):
                self.assertApproxEqual(B1, self.local_loss(R_D), uncertainty=0.02)

    @known_defect("PIP-22")
    def test_tight_elbow_bend_radius(self):
        """Table of B1 for R/D below 1: 0.21 (R/D)**-2.5."""
        for R_D, B1 in ((0.8, 0.37), (0.5, 1.18)):
            with self.subTest(R_D=R_D):
                self.assertApproxEqual(B1, self.local_loss(R_D), uncertainty=0.02)

    def test_elbow_angle(self):
        """Table of A1, the loss relative to the 90 degree elbow."""
        K_90 = self.local_loss()
        for angle, A1 in ((30, 0.45), (60, 0.78), (110, 1.13), (180, 1.40)):
            with self.subTest(angle=angle):
                ratio = self.local_loss(angle=angle * u.deg) / K_90
                self.assertApproxEqual(A1, ratio, uncertainty=0.01)

    def test_elbow_number(self):
        for N in (2, 5):
            K_1 = ht.piping.Elbow(1 * u.inch).K(1e5)
            self.assertApproxEqual(
                N * K_1, ht.piping.Elbow(1 * u.inch, N=N).K(1e5), uncertainty=1e-6
            )
            K_1 = ht.piping.PipeElbow(1).K(1e5)
            self.assertApproxEqual(
                N * K_1, ht.piping.PipeElbow(1, N=N).K(1e5), uncertainty=1e-6
            )

    def test_pipe_elbow_is_tube_elbow_of_same_size(self):
        """R/D and angle are used by the NPS elbow too: 2.375 x 0.218 inch."""
        kwargs = dict(R_D=1, angle=45 * u.deg)
        tube_elbow = ht.piping.Elbow(2.375 * u.inch, 0.218 * u.inch, **kwargs)
        pipe_elbow = ht.piping.PipeElbow(2, 80, **kwargs)
        self.assertApproxEqual(tube_elbow.K(1e5), pipe_elbow.K(1e5), uncertainty=1e-6)
        self.assertApproxEqual(tube_elbow.L, pipe_elbow.L, uncertainty=1e-6)

    def test_tee(self):
        """20 f_T straight and 60 f_T into the branch; f_T = 0.019 for 2 in."""
        for direction, K in (
            ("thru", 20 * 0.019),
            ("run", 20 * 0.019),
            ("branch", 60 * 0.019),
            ("side", 60 * 0.019),
        ):
            with self.subTest(direction=direction):
                tee = ht.piping.PipeTee(2, direction=direction)
                self.assertApproxEqual(K, tee.K(), uncertainty=0.01)
                tee = ht.piping.Tee(2.375 * u.inch, 0.154 * u.inch, direction=direction)
                self.assertApproxEqual(K, tee.K(), uncertainty=0.01)

    def test_tube_tee_number(self):
        K_1 = ht.piping.Tee(1 * u.inch).K()
        K_3 = ht.piping.Tee(1 * u.inch, N=3).K()
        self.assertApproxEqual(3 * K_1, K_3, uncertainty=1e-6)

    @known_defect("PIP-6")
    def test_pipe_tee_number(self):
        K_1 = ht.piping.PipeTee(1).K()
        K_3 = ht.piping.PipeTee(1, N=3).K()
        self.assertApproxEqual(3 * K_1, K_3, uncertainty=1e-6)

    @known_defect("PIP-31")
    @patch.object(ht.piping, "logger", MagicMock())
    def test_unknown_tee_direction_is_refused(self):
        with self.assertRaises((ValueError, ht.piping.PipingError)):
            ht.piping.Tee(1 * u.inch, direction="up")


class ValveCoefficientTest(ApproxTestCase):
    def test_crane_formulas(self):
        """Crane TP-410 2-10: K = 891 d**4 / Cv**2, Cv = 29.84 d**2 / K**0.5."""
        for ID, Cv in ((1, 1), (2, 45.0)):
            K = ht.piping.Cv_to_K(Cv, ID * u.inch)
            self.assertApproxEqual(891 * ID**4 / Cv**2, K, uncertainty=2e-3)
        Cv = ht.piping.K_to_Cv(4, 2 * u.inch)
        Cv = Cv.m_as(u.gal / u.min / u.psi**0.5)
        self.assertApproxEqual(29.84 * 2**2 / 4**0.5, Cv, uncertainty=2e-3)

    def test_round_trip(self):
        Cv = ht.piping.K_to_Cv(3.7, 1.5 * u.inch)
        K = ht.piping.Cv_to_K(Cv, 1.5 * u.inch)
        self.assertApproxEqual(3.7, K, uncertainty=1e-6)

    def test_valve_in_line(self):
        """Definition: Cv = 1 passes 1 gpm of 60 degF water at 1 psi."""
        water = ht.ThermState("water", P=5 * u.bar, T=Q_(60, u.degF))
        m_dot = 10 * u.gal / u.min * water.Dmass
        # The reference diameter must not change the pressure drop
        for D in (0.5 * u.inch, 2 * u.inch):
            piping = [ht.piping.Entrance(1 * u.inch, K=0), ht.piping.Valve(D, 10)]
            dP = ht.piping.dP_incomp(m_dot, water, piping)
            self.assertApproxEqual(1 * u.psi, dP, uncertainty=2e-3)

    @known_defect("PIP-33")
    def test_numpy_integer_Cv(self):
        """891 as for a plain integer; tables read from files give np.int64."""
        K = ht.piping.Valve(1 * u.inch, np.int64(1)).K()
        self.assertApproxEqual(891, K, uncertainty=2e-3)


class IncompressibleFlowTest(ApproxTestCase):
    """Expected value: m_dot = A sqrt(2 rho dP / K)."""

    def test_liquid_flow(self):
        water = ht.ThermState("water", P=3 * u.bar, T=300 * u.K)
        m_dot = 0.25 * pi * u.cm**2 * (2 * water.Dmass * 1 * u.bar / 10) ** 0.5
        m_calc = ht.piping.m_dot_incomp(water, [tube_with_K(10)], P_out=2 * u.bar)
        self.assertApproxEqual(m_dot.to(u.g / u.s), m_calc, uncertainty=1e-5)

    @known_defect("PIP-17")
    def test_liquid_flow_at_large_pressure_drop(self):
        """The 40 % limit is for gases; liquid density does not change."""
        water = ht.ThermState("water", P=10 * u.bar, T=300 * u.K)
        m_dot = 0.25 * pi * u.cm**2 * (2 * water.Dmass * 9 * u.bar / 10) ** 0.5
        m_calc = ht.piping.m_dot_incomp(water, [tube_with_K(10)], P_out=1 * u.bar)
        self.assertApproxEqual(m_dot.to(u.g / u.s), m_calc, uncertainty=1e-5)

    def test_gas_at_large_pressure_drop_is_refused(self):
        """Gas density halves here, so the incompressible formula is not valid."""
        air = ht.ThermState("air", P=2 * u.bar, T=300 * u.K)
        with self.assertRaises(ht.piping.HydraulicError):
            ht.piping.m_dot_incomp(air, [tube_with_K(10)], P_out=1 * u.bar)

    def test_inverse_with_friction(self):
        """dP_incomp gives back the pressure drop used for m_dot_incomp."""
        fluid = ht.ThermState("nitrogen", P=3 * u.bar, Q=0)
        piping = [ht.piping.Pipe(1, L=20 * u.m), ht.piping.PipeElbow(1, N=4)]
        m_dot = ht.piping.m_dot_incomp(fluid, piping, P_out=2.5 * u.bar)
        dP = ht.piping.dP_incomp(m_dot, fluid, piping)
        self.assertApproxEqual(0.5 * u.bar, dP, uncertainty=1e-4)

    def test_reverse_pressure_is_refused(self):
        air = ht.ThermState("air", P=1 * u.bar, T=300 * u.K)
        with self.assertRaises(ht.piping.HydraulicError):
            ht.piping.m_dot_incomp(air, [tube_with_K(10)], P_out=2 * u.bar)


class IsothermalFlowTest(ApproxTestCase):
    def setUp(self):
        self.N2 = ht.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)

    @staticmethod
    def flow(fluid, P_out, K, area):
        """Momentum balance of an ideal gas at constant temperature."""
        RT = 8.314463 * u.J / u.mol / u.K / fluid.molar_mass * fluid.T
        log_term = 2 * log(fluid.P / P_out)
        m_dot = area * ((fluid.P**2 - P_out**2) / (RT * (log_term + K))) ** 0.5
        return m_dot.to(u.g / u.s)

    def test_flow_and_pressure_drop(self):
        """Both functions satisfy the momentum balance above choking."""
        pipe = tube_with_K(5)
        for P_out in (4.5 * u.bar, 3 * u.bar):
            with self.subTest(P_out=P_out):
                m_dot = self.flow(self.N2, P_out, 5, pipe.area)
                m_calc = ht.piping.m_dot_isot(self.N2, pipe, P_out)
                self.assertApproxEqual(m_dot, m_calc, uncertainty=2e-3)
                dP = ht.piping.dP_isot(m_dot, self.N2, pipe)
                self.assertApproxEqual(5 * u.bar - P_out, dP, uncertainty=5e-3)

    def test_flow_with_friction(self):
        """Friction factor belongs to the final flow, not to the first guess."""
        pipe = ht.piping.Pipe(1, SCH=10, L=20 * u.m)
        P_out = 4 * u.bar
        m_dot = 1 * u.g / u.s
        for _ in range(20):
            Re = 4 * m_dot / (pi * pipe.ID * self.N2.viscosity)
            f = colebrook(Re.m_as(u.dimensionless), float(pipe.eps / pipe.ID))
            m_dot = self.flow(self.N2, P_out, float(f * pipe.L / pipe.ID), pipe.area)
        m_calc = ht.piping.m_dot_isot(self.N2, pipe, P_out)
        self.assertApproxEqual(m_dot, m_calc, uncertainty=0.01)
        dP = ht.piping.dP_isot(m_calc, self.N2, pipe)
        self.assertApproxEqual(1 * u.bar, dP, uncertainty=1e-3)

    def test_flow_rises_until_choked(self):
        """Limit for K = 1 is near 2.8 bar outlet pressure."""
        flows = [
            ht.piping.m_dot_isot(self.N2, tube_with_K(1), P * u.bar)
            for P in (4.5, 4, 3.5, 3)
        ]
        self.assertEqual(sorted(flows), flows)

    @known_defect("PIP-4")
    def test_flow_does_not_fall_below_choking_pressure(self):
        """Raising ChokedFlow is accepted as well: open decision D8."""
        m_dot = ht.piping.m_dot_isot(self.N2, tube_with_K(1), 3 * u.bar)
        try:
            m_low = ht.piping.m_dot_isot(self.N2, tube_with_K(1), 1 * u.bar)
        except ht.piping.ChokedFlow:
            return
        self.assertGreaterEqual(m_low, m_dot)

    @known_defect("PIP-20")
    def test_flow_into_vacuum(self):
        """Leak into vacuum; raising ChokedFlow is accepted too (D8)."""
        m_dot = ht.piping.m_dot_isot(self.N2, tube_with_K(1), 3 * u.bar)
        try:
            m_vac = ht.piping.m_dot_isot(self.N2, tube_with_K(1), 0 * u.bar)
        except ht.piping.ChokedFlow:
            return
        self.assertGreaterEqual(m_vac, m_dot)

    def test_small_pressure_drop_is_incompressible(self):
        """At 2 % drop the density hardly changes: Darcy equation."""
        pipe = tube_with_K(10)
        m_dot = pipe.area * (2 * self.N2.Dmass * 0.1 * u.bar / 10) ** 0.5
        m_calc = ht.piping.m_dot_isot(self.N2, pipe, 4.9 * u.bar)
        self.assertApproxEqual(m_dot.to(u.g / u.s), m_calc, uncertainty=0.02)

    @known_defect("PIP-5")
    def test_small_pressure_drop_of_cold_vapour(self):
        """As above for helium vapour with compressibility factor 0.69."""
        helium = ht.ThermState("helium", P=1.5 * u.bar, T=5 * u.K)
        pipe = tube_with_K(10)
        m_dot = pipe.area * (2 * helium.Dmass * 0.03 * u.bar / 10) ** 0.5
        m_calc = ht.piping.m_dot_isot(helium, pipe, 1.47 * u.bar)
        self.assertApproxEqual(m_dot.to(u.g / u.s), m_calc, uncertainty=0.02)

    def test_choking_limit(self):
        """Limit at outlet Mach 1 / sqrt(k): K = 1 / a - 1 + ln(a), a = k M1**2.

        Outlet pressure is then P1 sqrt(a). Rennels, chapter 4. Here a = 0.5, so
        the limit is 3.54 bar. Very close to it a density change of 0.1 % moves
        the outlet pressure by 5 %, so the check is made at 3.8 bar.
        """
        a = 0.5
        K = 1 / a - 1 + log(a)
        pipe = tube_with_K(K)
        m_dot = self.flow(self.N2, 3.8 * u.bar, K, pipe.area)
        dP = ht.piping.dP_isot(m_dot, self.N2, pipe)
        self.assertApproxEqual(1.2 * u.bar, dP, uncertainty=0.02)
        m_limit = self.flow(self.N2, 5 * u.bar * sqrt(a), K, pipe.area)
        with self.assertRaises(ht.piping.ChokedFlow):
            ht.piping.dP_isot(1.01 * m_limit, self.N2, pipe)

    def test_inlet_above_limiting_mach_is_refused(self):
        """No isothermal solution above Mach 1 / sqrt(k) = 0.845."""
        pipe = tube_with_K(1e-3)
        m_dot = 0.9 * self.N2.speed_sound * self.N2.Dmass * pipe.area
        with self.assertRaises(ht.piping.ChokedFlow):
            ht.piping.dP_isot(m_dot, self.N2, pipe)

    @known_defect("PIP-19")
    def test_no_false_choking_in_short_pipe(self):
        """Inlet Mach 0.74 and outlet Mach 0.77 are below 1 / sqrt(k)."""
        pipe = tube_with_K(0.02)
        m_dot = self.flow(self.N2, 4.8 * u.bar, 0.02, pipe.area)
        dP = ht.piping.dP_isot(m_dot, self.N2, pipe)
        self.assertApproxEqual(0.2 * u.bar, dP, uncertainty=0.02)


class AdiabaticFlowTest(ApproxTestCase):
    def setUp(self):
        self.N2 = ht.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)

    def test_fanno_table(self):
        """White, table B.3 for k = 1.4: M, f L* / D, P / P*."""
        for M, K, P_ratio in (
            (0.1, 66.9216, 10.9435),
            (0.3, 5.2993, 3.6191),
            (0.5, 1.0691, 2.1381),
            (0.9, 0.0145, 1.1291),
        ):
            with self.subTest(M=M):
                K_calc = ht.piping.K_lim(M, 1.4)
                self.assertAlmostEqual(K, K_calc, delta=1e-4 * max(K, 1))
                P = P_ratio * u.bar
                P_sonic = ht.piping.P_crit(P, M, 1.4)
                self.assertApproxEqual(1 * u.bar, P_sonic, uncertainty=1e-4)
                P_sonic = ht.piping.P_from_M(P, M, 1, 1.4)
                self.assertApproxEqual(1 * u.bar, P_sonic, uncertainty=1e-4)

    def test_isentropic_table(self):
        """White, table B.1: P / P0 = 0.8430 at Mach 0.5, 0.5283 at 1."""
        for M, ratio in ((0.5, 0.8430), (1, 0.5283)):
            P_total = ht.piping.P_total(ratio * u.bar, M, 1.4)
            self.assertApproxEqual(1 * u.bar, P_total, uncertainty=1e-4)
        # Critical pressure ratio 0.528 for air, 0.487 for a monatomic gas
        self.assertApproxEqual(0.528, ht.piping.rc(ht.AIR), uncertainty=2e-3)
        helium = ht.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        self.assertApproxEqual(0.487, ht.piping.rc(helium), uncertainty=2e-3)

    def test_invalid_mach_and_K_are_refused(self):
        with self.assertRaises(ValueError):
            ht.piping.K_lim(0, 1.4)
        with self.assertRaises(ht.piping.HydraulicError):
            ht.piping.M_Klim(-0.1, 1.4)

    def test_sonic_mass_flux_limit(self):
        """Maximum m_dot / A = 0.6847 P0 / sqrt(R T0) for k = 1.4, White 9.4."""
        RT = 8.314463 * u.J / u.mol / u.K / self.N2.molar_mass * self.N2.T
        area = 1 * u.cm**2
        m_max = (0.6847 * self.N2.P / RT**0.5 * area).to(u.g / u.s)
        self.assertGreater(ht.piping.Mach_total(self.N2, 0.99 * m_max, area), 0.85)
        with self.assertRaises(ht.piping.ChokedFlow):
            ht.piping.Mach_total(self.N2, 1.01 * m_max, area)

    def test_flow_against_real_gas_integration(self):
        """K found from the balances in fanno_K is the K of the pipe."""
        pipe = tube_with_K(10)
        for state in ("static", "total"):
            for P_out in (4.9 * u.bar, 3 * u.bar):
                with self.subTest(state=state, P_out=P_out):
                    m_dot = ht.piping.m_dot_adiab(self.N2, pipe, P_out, state)
                    K = fanno_K(self.N2, m_dot, pipe.area, P_out, state)
                    self.assertApproxEqual(10, K, uncertainty=5e-3)

    def test_dense_helium_from_total_state(self):
        """Same balance for helium at 6 K, 10 bar and 2 % pressure drop."""
        helium = ht.ThermState("helium", P=10 * u.bar, T=6 * u.K)
        pipe = tube_with_K(10)
        m_dot = ht.piping.m_dot_adiab(helium, pipe, 9.8 * u.bar)
        K = fanno_K(helium, m_dot, pipe.area, 9.8 * u.bar, "total")
        self.assertApproxEqual(10, K, uncertainty=0.03)

    @known_defect("PIP-2")
    def test_dense_helium_from_static_state(self):
        """The balance also has to close when the inlet state is static."""
        helium = ht.ThermState("helium", P=10 * u.bar, T=6 * u.K)
        pipe = tube_with_K(10)
        m_dot = ht.piping.m_dot_adiab(helium, pipe, 9.8 * u.bar, "static")
        K = fanno_K(helium, m_dot, pipe.area, 9.8 * u.bar)
        self.assertApproxEqual(10, K, uncertainty=0.03)

    @known_defect("PIP-2")
    def test_cold_vapour_from_static_state(self):
        """Helium vapour at 5 K: the error has the opposite sign."""
        helium = ht.ThermState("helium", P=1.5 * u.bar, T=5 * u.K)
        pipe = tube_with_K(10)
        m_dot = ht.piping.m_dot_adiab(helium, pipe, 1.47 * u.bar, "static")
        K = fanno_K(helium, m_dot, pipe.area, 1.47 * u.bar)
        self.assertApproxEqual(10, K, uncertainty=0.03)

    def test_pressure_drop_from_static_state(self):
        """dP_adiab is the inverse of m_dot_adiab."""
        pipe = tube_with_K(1)
        for P_out in (4.9 * u.bar, 3 * u.bar):
            m_dot = ht.piping.m_dot_adiab(self.N2, pipe, P_out, "static")
            dP = ht.piping.dP_adiab(m_dot, self.N2, pipe, "static")
            self.assertApproxEqual(5 * u.bar - P_out, dP, uncertainty=1e-3)

    @known_defect("PIP-1")
    def test_pressure_drop_from_total_state(self):
        """The drop ends at the static outlet pressure of m_dot_adiab.

        It may start at the total or at the static inlet pressure: that is
        open decision D7, so either one is accepted.
        """
        pipe = tube_with_K(1)
        P_out = 3 * u.bar
        m_dot = ht.piping.m_dot_adiab(self.N2, pipe, P_out)
        M = ht.piping.Mach_total(self.N2, m_dot, pipe.area)
        P_static = 5 * u.bar / (1 + 0.2 * M**2) ** 3.5  # k = 1.4
        dP = ht.piping.dP_adiab(m_dot, self.N2, pipe)
        errors = [abs(float(dP / (P_in - P_out)) - 1) for P_in in (5 * u.bar, P_static)]
        self.assertLess(min(errors), 0.01)

    def test_choked_flow(self):
        """Table B.3: K = 5.2993 allows an inlet Mach number of 0.3."""
        pipe = tube_with_K(5.2993)
        flows = [
            ht.piping.m_dot_adiab(self.N2, pipe, P_out * u.bar, "static")
            for P_out in (1.3, 1, 0)
        ]
        for m_dot in flows:
            v = m_dot / (pipe.area * self.N2.Dmass)
            M = float(v / self.N2.speed_sound)
            self.assertApproxEqual(0.3, M, uncertainty=5e-3)
        # Outlet above the critical pressure 5 / 3.6191 bar: less flow
        m_dot = ht.piping.m_dot_adiab(self.N2, pipe, 2 * u.bar, "static")
        self.assertLess(m_dot, 0.999 * flows[0])
        # More flow than the limit cannot pass
        for state in ("static", "total"):
            with self.assertRaises(ht.piping.ChokedFlow):
                ht.piping.dP_adiab(1.05 * flows[0], self.N2, pipe, state)

    @known_defect("PIP-21")
    def test_choked_flow_in_very_short_pipe(self):
        """Table B.3: K = 0.0033 allows an inlet Mach number of 0.95."""
        pipe = tube_with_K(0.0033)
        m_dot = ht.piping.m_dot_adiab(self.N2, pipe, 1 * u.bar, "static")
        M = float(m_dot / (pipe.area * self.N2.Dmass * self.N2.speed_sound))
        self.assertApproxEqual(0.95, M, uncertainty=5e-3)

    def test_flow_input_checks(self):
        pipe = tube_with_K(10)
        self.assertEqual(0 * u.g / u.s, ht.piping.m_dot_adiab(self.N2, pipe, self.N2.P))
        with self.assertRaisesRegex(ht.piping.HydraulicError, "Input pressure"):
            ht.piping.m_dot_adiab(self.N2, pipe, 6 * u.bar)
        with self.assertRaises(ValueError):
            ht.piping.m_dot_adiab(self.N2, pipe, state="stagnation")

    def test_solver_without_solution_raises(self):
        """A residual that never changes sign must not give a number."""
        with self.assertRaises(ht.piping.HydraulicError):
            ht.piping._bracket_adiabatic_m_dot(lambda m_dot: 1.0)

    @known_defect("PIP-29")
    def test_zero_flow_has_zero_pressure_drop(self):
        dP = ht.piping.dP_adiab(0 * u.g / u.s, self.N2, tube_with_K(10))
        self.assertAlmostEqual(0, dP.m_as(u.Pa), places=6)

    @known_defect("PIP-29")
    def test_pressure_drop_refuses_unknown_state(self):
        """Same check as in m_dot_adiab."""
        with self.assertRaises(ValueError):
            ht.piping.dP_adiab(
                1 * u.g / u.s, self.N2, tube_with_K(10), state="stagnation"
            )


class PressureDesignTest(ApproxTestCase):
    """B31.3 304.1. With Y = 1 it is the force balance P * ID = 2 * t * S."""

    S = 16700 * u.psi

    def setUp(self):
        # Minimum wall after 12.5 % tolerance and allowance: 0.155 inch
        self.tube = ht.piping.Tube(4 * u.inch, wall=0.2 * u.inch, c=0.02 * u.inch)
        self.t = 0.155 * u.inch

    def test_rating_is_a_force_balance(self):
        P = ht.piping.pressure_rating(self.tube, S=self.S, E=1, W=1, Y=1)
        P_exp = 2 * self.t * self.S / (4 * u.inch - 2 * self.t)
        self.assertApproxEqual(P_exp, P, uncertainty=1e-6)

    def test_rating_scales_with_quality_factors(self):
        """E and W reduce the allowed stress, so they scale the rating."""
        P = ht.piping.pressure_rating(self.tube, S=self.S, E=1, W=1, Y=0.4)
        P_red = ht.piping.pressure_rating(self.tube, S=self.S, E=0.8, W=0.5, Y=0.4)
        self.assertApproxEqual(0.4 * P, P_red, uncertainty=1e-6)

    def test_rating_is_inverse_of_required_thickness(self):
        """With allowance, E, W and Y: thickness needed is the wall there is."""
        kwargs = dict(S=self.S, E=0.85, W=0.9, Y=0.4)
        P = ht.piping.pressure_rating(self.tube, **kwargs)
        t_m = ht.piping.pressure_req_thick(self.tube, P, **kwargs)
        self.assertApproxEqual(0.175 * u.inch, t_m, uncertainty=1e-6)

    @known_defect("PIP-12")
    def test_rating_method(self):
        """The method gives the same force balance as the function."""
        P = self.tube.pressure_rating(S=self.S, E=1, W=1, Y=1)
        P_exp = 2 * self.t * self.S / (4 * u.inch - 2 * self.t)
        self.assertApproxEqual(P_exp, P, uncertainty=1e-6)

    @known_defect("PIP-14")
    def test_rating_is_never_negative(self):
        """No wall is left after the allowance: zero or an error."""
        tube = ht.piping.Tube(1 * u.inch, wall=0.065 * u.inch, c=0.1 * u.inch)
        try:
            P = ht.piping.pressure_rating(tube, S=self.S, E=1, W=1, Y=0.4)
        except (ht.piping.PipingError, ValueError):
            return
        self.assertGreaterEqual(P, 0 * u.psi)

    @known_defect("PIP-13")
    @patch.object(ht.piping, "logger", MagicMock())
    def test_thick_wall_does_not_return_none(self):
        """Above t = D / 6 the formula is not valid; None is not a result."""
        try:
            t_m = ht.piping.pressure_req_thick(
                self.tube, 8000 * u.psi, S=self.S, E=1, W=1, Y=0.4
            )
        except (ht.piping.PipingError, ValueError):
            return
        self.assertIsNotNone(t_m)

    @patch.object(ht.piping, "logger", MagicMock())
    def test_thin_wall_formula_is_not_used_for_thick_wall(self):
        """B31.3 304.1.2 (b): not valid from t = D / 6 = 0.667 inch.

        The formula would give 0.804 inch here, while P / (S E) is 0.24 and so
        below its own limit of 0.385. None is the present answer (PIP-13).
        """
        P = 4000 * u.psi
        try:
            t_m = ht.piping.pressure_req_thick(
                self.tube, P, S=self.S, E=1, W=0.5, Y=0.4
            )
        except (ht.piping.PipingError, ValueError):
            return
        if t_m is not None:
            t_thin = 4000 * 4 / (2 * (16700 * 0.5 + 0.4 * 4000)) + 0.02
            self.assertNotAlmostEqual(t_thin, t_m.m_as(u.inch), places=2)

    @patch.object(ht.piping, "logger", MagicMock())
    def test_deprecated_design_thickness(self):
        """B31.3 example H301: 2.04 mm for NPS 8 at 2068 kPa, plus 2.5 mm."""
        pipe = ht.piping.Pipe(8, c=2.5 * u.mm)
        P = 2068 * u.kPa
        kwargs = dict(S=110 * u.MPa, E=1, W=1, Y=0.4)
        t_m = ht.piping.pressure_design_thick(pipe, P, **kwargs)
        self.assertApproxEqual(4.54 * u.mm, t_m, uncertainty=2e-3)
        # Bend factor: same as a straight pipe with S / I
        t_bend = ht.piping.pressure_design_thick(pipe, P, 1.25, **kwargs)
        kwargs_bend = dict(kwargs, S=kwargs["S"] / 1.25)
        t_tube = ht.piping.pressure_req_thick(pipe, P, **kwargs_bend)
        self.assertApproxEqual(t_tube, t_bend, uncertainty=1e-6)
        # The method takes the absolute pressure instead of the difference
        t_m = pipe.pressure_design_thick(P + 1 * u.atm, **kwargs)
        self.assertApproxEqual(4.54 * u.mm, t_m, uncertainty=2e-3)

    @patch.object(ht.piping, "logger", MagicMock())
    def test_piping_stress(self):
        """Hoop stress S = P * ID / (2 t) from the force balance (Y = 1)."""
        # Practically no mill tolerance, so that PIP-36 plays no role
        tube = ht.piping.Tube(
            4 * u.inch, wall=0.2 * u.inch, c=0.05 * u.inch, wall_tol=1e-9 * u.inch
        )
        S = ht.piping.piping_stress(tube, 500 * u.psi, E=1, W=1, Y=1)
        # 0.15 inch wall left after allowance
        self.assertApproxEqual(500 * u.psi * 3.7 / 0.3, S, uncertainty=1e-6)
        # A weld with E W = 0.4 needs a material 2.5 times as strong
        S_weld = ht.piping.piping_stress(tube, 500 * u.psi, E=0.8, W=0.5, Y=1)
        self.assertApproxEqual(2.5 * S, S_weld, uncertainty=1e-6)

    @known_defect("PIP-36")
    @patch.object(ht.piping, "logger", MagicMock())
    def test_piping_stress_at_rated_pressure(self):
        """At the rated pressure the stress equals the allowable stress."""
        P = ht.piping.pressure_rating(self.tube, S=self.S, E=1, W=1, Y=0.4)
        S = ht.piping.piping_stress(self.tube, P, E=1, W=1, Y=0.4)
        self.assertApproxEqual(self.S, S, uncertainty=1e-3)

    def test_bend_factors(self):
        """B31.3 304.2.1 for R1 / D = 1.5: (6 - 1) / (6 - 2), (6 + 1) / (6 + 2)."""
        D = 2 * u.inch
        self.assertApproxEqual(1.25, ht.piping.I_intrados(1.5 * D, D), 1e-6)
        self.assertApproxEqual(0.875, ht.piping.I_extrados(1.5 * D, D), 1e-6)
        # A bend of very large radius is a straight pipe
        self.assertApproxEqual(1, ht.piping.I_intrados(1e4 * D, D), 1e-4)
        self.assertApproxEqual(1, ht.piping.I_extrados(1e4 * D, D), 1e-4)

    def test_bend_factor_in_required_thickness(self):
        """I divides the allowed stress: same as a tube with S / I."""
        P = 500 * u.psi
        t_bend = ht.piping.pressure_req_thick(
            self.tube, P, 1.25, S=self.S, E=1, W=1, Y=0.4
        )
        t_tube = ht.piping.pressure_req_thick(
            self.tube, P, S=self.S / 1.25, E=1, W=1, Y=0.4
        )
        self.assertApproxEqual(t_tube, t_bend, uncertainty=1e-6)


class ReinforcementTest(ApproxTestCase):
    """Area replacement of B31.3 304.3.3: NPS 4 branch on NPS 8, SCH 10.

    The reinforcement zone reaches d2 = 4.29 inch to each side of the branch
    axis, so metal of a pad beyond Lr = 8.58 inch does not count.
    """

    kwargs = dict(S=16700 * u.psi, E=1, W=1, Y=0.4)

    def branch(self, P, Tr=0, Lr=0):
        return ht.piping.calculate_branch_reinforcement(
            ht.piping.Pipe(8, SCH=10),
            ht.piping.Pipe(4, SCH=10),
            P * u.psi,
            Tr=Tr * u.inch,
            Lr=Lr * u.inch,
            **self.kwargs,
        )

    def reported_safe(self, P, Tr, Lr):
        """An error also counts as "not reported as safe"."""
        try:
            return self.branch(P, Tr, Lr).safe
        except (ht.piping.PipingError, ValueError):
            return False

    def test_pad_inside_the_zone(self):
        """At 400 psi a pad 0.05 inch thick is too thin, 0.125 inch is enough."""
        self.assertApproxEqual(4.29 * u.inch, self.branch(400).d2, uncertainty=1e-3)
        self.assertFalse(self.branch(400).safe)
        self.assertFalse(self.branch(400, Tr=0.05, Lr=8.5).safe)
        result = self.branch(400, Tr=0.125, Lr=8.5)
        self.assertTrue(result.safe)
        # Pad area on both sides of the 4.5 inch branch
        self.assertApproxEqual(0.125 * 4 * u.inch**2, result.A4, uncertainty=1e-6)

    @known_defect("PIP-9")
    def test_pad_metal_outside_the_zone_does_not_count(self):
        """The 0.05 inch pad stays too thin, however wide it is."""
        self.assertFalse(self.reported_safe(400, Tr=0.05, Lr=20))

    @known_defect("PIP-9")
    def test_header_wall_below_design_thickness(self):
        """600 psi needs 600 * 8.625 / (2 * 16940) = 0.153 inch of header wall.

        Only 0.1295 inch is there, so no pad can make the header safe.
        """
        self.assertFalse(self.reported_safe(600, Tr=0.25, Lr=8.5))

    def test_zone_ends_at_header_diameter(self):
        """d2 is not more than the header OD: 45 degree branch of equal size."""
        pipe = ht.piping.Pipe(8, SCH=10)
        result = ht.piping.calculate_branch_reinforcement(
            pipe, pipe, 100 * u.psi, beta=45 * u.deg, **self.kwargs
        )
        self.assertApproxEqual(8.625 * u.inch, result.d2, uncertainty=1e-6)

    def test_small_branch_with_different_allowances(self):
        """304.3.3 by hand: NPS 1/2 on NPS 8, both SCH 80, 1000 psi.

        The zone is set by the walls here, d2 = Tb + Th + d1 / 2 after allowances.
        """
        c_h, c_b = 0.05, 0.02
        T_h, T_b = 0.875 * 0.5 - c_h, 0.875 * 0.147 - c_b
        t_h, t_b = (1000 * D / (2 * (16700 + 0.4 * 1000)) for D in (8.625, 0.84))
        d1 = 0.84 - 2 * T_b
        d2 = T_b + T_h + d1 / 2
        self.assertGreater(d2, d1)
        result = ht.piping.calculate_branch_reinforcement(
            ht.piping.Pipe(8, SCH=80, c=c_h * u.inch),
            ht.piping.Pipe(0.5, SCH=80, c=c_b * u.inch),
            1000 * u.psi,
            **self.kwargs,
        )
        self.assertApproxEqual(d2 * u.inch, result.d2, uncertainty=1e-6)
        area = u.inch**2
        self.assertApproxEqual(t_h * d1 * area, result.A1, uncertainty=1e-6)
        A2 = (2 * d2 - d1) * (T_h - t_h) * area
        self.assertApproxEqual(A2, result.A2, uncertainty=1e-6)
        A3 = 2 * 2.5 * T_b * (T_b - t_b) * area
        self.assertApproxEqual(A3, result.A3, uncertainty=1e-6)

    def test_closure(self):
        """Flat plate 1 inch thick, 0.5 inch needed, NPS 4 SCH 40 branch."""
        result = ht.piping.calculate_closure_reinforcement(
            1 * u.inch,
            0.5 * u.inch,
            0 * u.inch,
            ht.piping.Pipe(4),
            500 * u.psi,
            **self.kwargs,
        )
        T_b = 0.875 * 0.237
        t_b = 500 * 4.5 / (2 * (16700 + 0.4 * 500))
        d1 = 4.5 - 2 * T_b
        self.assertApproxEqual(d1 * u.inch, result.d2, uncertainty=1e-6)
        self.assertApproxEqual(0.5 * d1 * u.inch**2, result.A1, uncertainty=1e-6)
        self.assertApproxEqual(0.5 * d1 * u.inch**2, result.A2, uncertainty=1e-6)
        A3 = 2 * 2.5 * T_b * (T_b - t_b) * u.inch**2
        self.assertApproxEqual(A3, result.A3, uncertainty=1e-6)
        self.assertEqual(0, result.A4.m)
        self.assertTrue(result.safe)

    def test_closure_without_spare_thickness(self):
        """Plate as thin as required: the opening is not reinforced."""
        result = ht.piping.calculate_closure_reinforcement(
            0.5 * u.inch,
            0.5 * u.inch,
            0 * u.inch,
            ht.piping.Pipe(4),
            500 * u.psi,
            **self.kwargs,
        )
        self.assertFalse(result.safe)


class ParallelPlateReliefTest(ApproxTestCase):
    """Force balance on the plate, written out by hand."""

    def relief(self, dx_precomp, W_plate):
        springs = dict(N=4, k=100 * u.lbf / u.inch, dx_precomp=dx_precomp)
        plate = dict(OD_plate=7.5 * u.inch, OD_O_ring=7 * u.inch, W_plate=W_plate)
        supply = ht.piping.Pipe(6, SCH=10)  # ID 6.357 inch
        return ht.piping.ParallelPlateRelief(springs, plate, supply)

    @staticmethod
    def pressure_area():
        """Integral of p / P: 1 over the supply pipe, linear to 0 at plate OD."""
        r1, r2 = 6.357 / 2, 7.5 / 2
        return (pi * r1**2 + pi / 3 * (r2**2 + r1 * r2 - 2 * r1**2)) * u.inch**2

    # Lift for which the gap at the plate OD equals the supply pipe area
    lift = 6.357**2 / 4 / 7.5 * u.inch

    def test_set_pressure(self):
        """4 springs * 100 lbf/in * 0.5 in + 20 lbf on the 7 in O-ring."""
        relief = self.relief(0.5 * u.inch, 20 * u.lbf)
        P_exp = 220 / (pi * 7**2 / 4) * u.psi
        self.assertApproxEqual(P_exp, relief.P_set(), uncertainty=1e-6)

    def test_open_pressure_without_precompression_and_weight(self):
        """Only the spring force of the lift is left."""
        relief = self.relief(0 * u.inch, 0 * u.lbf)
        F = 4 * 100 * u.lbf / u.inch * self.lift
        P_exp = (F / self.pressure_area()).to(u.psi)
        self.assertApproxEqual(P_exp, relief.P_open(), uncertainty=0.02)

    @known_defect("PIP-3")
    def test_open_pressure(self):
        """Springs are compressed by pre-compression plus lift; plate weighs."""
        relief = self.relief(0.5 * u.inch, 20 * u.lbf)
        F = 4 * 100 * u.lbf / u.inch * (0.5 * u.inch + self.lift) + 20 * u.lbf
        P_exp = (F / self.pressure_area()).to(u.psi)
        self.assertApproxEqual(P_exp, relief.P_open(), uncertainty=0.02)

    def test_wrong_units_are_refused(self):
        with self.assertRaises(pint.DimensionalityError):
            self.relief(0.5 * u.lbf, 20 * u.lbf)
        with self.assertRaises(pint.DimensionalityError):
            self.relief(0.5 * u.inch, 20 * u.lb)  # mass instead of weight


class VolumeAndStoredEnergyTest(ApproxTestCase):
    def setUp(self):
        self.N2 = ht.ThermState("nitrogen", P=100 * u.psi, T=300 * u.K)

    @staticmethod
    def total_volume(piping):
        """Sum of the volume column, in cubic feet."""
        return sum(float(row[2]) for row in ht.piping.volume(piping))

    def test_volume(self):
        """10 ft of 2 inch bore and 5 ft of a 4 x 2 inch annulus."""
        piping = [
            ht.piping.Tube(2.2 * u.inch, wall=0.1 * u.inch, L=10 * u.ft),
            ht.piping.Annulus(4 * u.inch, 2 * u.inch, L=5 * u.ft),
        ]
        V = pi / 4 * (2**2 * 10 + (4**2 - 2**2) * 5) / 144
        self.assertApproxEqual(V, self.total_volume(piping), uncertainty=0.005)
        lengths = [float(row[1]) for row in ht.piping.volume(piping)]
        self.assertEqual([10, 5], lengths)

    @known_defect("PIP-35")
    def test_volume_of_repeated_elbows(self):
        """Three elbows hold three times the volume of one."""
        V_1 = self.total_volume([ht.piping.Elbow(4 * u.inch)])
        V_3 = self.total_volume([ht.piping.Elbow(4 * u.inch, N=3)])
        self.assertApproxEqual(3 * V_1, V_3, uncertainty=0.02)

    def test_small_branch_does_not_lower_stored_energy(self):
        """The largest pipe counts, wherever it stands in the list."""
        large = ht.piping.Pipe(6, L=10 * u.ft)
        small = ht.piping.Pipe(1, L=10 * u.ft)
        E_large = ht.piping.piping_stored_energy(self.N2, [large])
        for piping in ([large, small], [small, large]):
            E = ht.piping.piping_stored_energy(self.N2, piping)
            self.assertGreaterEqual(E, 0.999 * E_large)

    @known_defect("PIP-8")
    def test_splitting_a_pipe_keeps_stored_energy(self):
        """120 pieces of 1 inch are the same straight pipe as one of 10 ft."""
        whole = [ht.piping.Pipe(1, L=10 * u.ft)]
        split = [ht.piping.Pipe(1, L=1 * u.inch) for _ in range(120)]
        E_whole = ht.piping.piping_stored_energy(self.N2, whole)
        E_split = ht.piping.piping_stored_energy(self.N2, split)
        self.assertApproxEqual(E_whole, E_split, uncertainty=1e-3)

    @known_defect("PIP-16")
    def test_valve_in_line_adds_no_stored_energy(self):
        """A valve has no volume, and the pipe is longer than 8 diameters."""
        pipe = ht.piping.Pipe(1, L=10 * u.ft)
        E_pipe = ht.piping.piping_stored_energy(self.N2, [pipe])
        piping = [pipe, ht.piping.Valve(1 * u.inch, 10)]
        E = ht.piping.piping_stored_energy(self.N2, piping)
        self.assertApproxEqual(E_pipe, E, uncertainty=1e-3)

    @known_defect("PIP-16")
    def test_stored_energy_of_short_annulus(self):
        """Shorter than 8 of any of its diameters: the whole volume counts."""
        annulus = ht.piping.Annulus(4 * u.inch, 3.5 * u.inch, L=2 * u.inch)
        V = pi / 4 * (4**2 - 3.5**2) * 2 * u.inch**3
        E_exp = ht.stored_energy(self.N2, V)
        E = ht.piping.piping_stored_energy(self.N2, [annulus])
        self.assertApproxEqual(E_exp, E, uncertainty=1e-3)
