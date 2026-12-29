"""Relief sizing: API 520 and CGA S-1.3."""

import math
import unittest

from CoolProp.CoolProp import PropsSI

import CryoToolBox as ctb
from tests.common import (
    ApproxTestCase,
    ht,
    known_defect,
    Q_,
    setUpModule,
    skip_RP_test,
    u,
)

R_UNIV = 8.314462618  # J/(mol*K)
FLUX = u.kg / (u.s * u.m**2)
J_KGK = u.J / (u.kg * u.K)


def choked_factor(k):
    """Return m*sqrt(R*T)/(P*A) of choked ideal-gas flow.

    White, Fluid Mechanics, eq. 9.46: 0.6847 for k = 1.4, 0.7262 for k = 5/3.
    """
    return k**0.5 * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1)))


def isentropic_flux(name, P1, P2, *second, steps=300):
    """Return the largest isentropic mass flux between two pressures.

    Energy balance along s = const with CoolProp called directly:
    G = rho * (2 * (h1 - h))**0.5. ``second`` is the second CoolProp input at
    the inlet, for example ``"Q", 1``. Raw SI units, in and out.
    """
    h1 = PropsSI("Hmass", "P", P1, *second, name)
    s1 = PropsSI("Smass", "P", P1, *second, name)
    flux = 0
    for i in range(1, steps + 1):
        P = P1 + (P2 - P1) * i / steps
        rho = PropsSI("Dmass", "P", P, "Smass", s1, name)
        h = PropsSI("Hmass", "P", P, "Smass", s1, name)
        flux = max(flux, rho * (2 * max(h1 - h, 0)) ** 0.5)
    return flux


def propane_butane(backend):
    """Return the inlet state of the API 520 examples: 50/50 mol, 627 R."""
    fluid = ht.ThermState("propane&butane", backend=backend)
    fluid.set_mole_fractions(0.5, 0.5)
    fluid.update_kw(T=627 * u.degR, P=97.2 * u.psi)
    return fluid


class ProbeState:
    """ThermState that can run out of property data or of patience.

    Every state update below ``P_min`` raises ValueError, as CoolProp does when
    a flash fails. More than ``max_updates`` updates raise RuntimeError, so that
    an endless loop ends the test instead of hanging it.
    """

    def __init__(self, state, P_min=0 * u.Pa, max_updates=5000):
        self._state = state
        self._P_min = P_min
        self._left = max_updates

    def copy(self):
        return ProbeState(self._state.copy(), self._P_min, self._left)

    def __getattr__(self, name):
        value = getattr(self._state, name)
        if not name.startswith("update"):
            return value

        def update(*args, **kwargs):
            self._left -= 1
            if self._left < 0:
                raise RuntimeError("Too many state updates: endless loop")
            value(*args, **kwargs)
            if self._state.P < self._P_min:
                raise ValueError("No property data at this pressure")

        return update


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

    def test_API_subsonic_heos(self):
        """API 520 subsonic example (6.55 in2) without REFPROP, runs on CI.

        From the numbers printed in the example, M = 51, Z = 0.90, F2 = 0.86:
        53500/(735*0.86*0.975) * (0.90*627/(51*97.2*(97.2-77.2)))**0.5 = 6.55.
        """
        fluid = propane_butane("HEOS")
        self.assertApproxEqual(51, fluid.M, uncertainty=0.01)
        self.assertApproxEqual(0.90, fluid.Z, uncertainty=0.01)
        A_calc = ht.A_relief_API(53500 * u.lb / u.hr, fluid, P_back=77.2 * u.psi)
        self.assertApproxEqual(6.55 * u.inch**2, A_calc, uncertainty=0.02)

    @known_defect("THM-1")
    def test_API_sonic_heos(self):
        """API 520 critical-flow example (5.73 in2) without REFPROP.

        The state is checked in test_API_subsonic_heos. The mixture cannot be
        copied to ambient conditions, so the constant C is not available.
        """
        fluid = propane_butane("HEOS")
        A_calc = ht.A_relief_API(53500 * u.lb / u.hr, fluid, P_back=Q_(0, u.psig))
        self.assertApproxEqual(5.73 * u.inch**2, A_calc, uncertainty=0.02)

    def test_API_pure_gas(self):
        """Area of a warm gas against the ideal-gas nozzle equation in SI units.

        G = P1*(2k/(k-1)/(R*T) * (r**(2/k) - r**((k+1)/k)))**0.5, where r is the
        pressure ratio, not below the critical one. Checks the constants of both
        API equations: C for critical flow and 735 for subcritical flow. At
        2.5 bar the back pressure is 41 % of the inlet pressure, still critical.
        """
        K_d = 0.975
        P_back = 1 * u.atm
        T = 300 * u.K
        for name, k in (("nitrogen", 1.4), ("helium", 5 / 3)):
            for P in (10 * u.bar, 2.5 * u.bar, 1.5 * u.bar):
                with self.subTest(fluid=name, P=P):
                    r_crit = (2 / (k + 1)) ** (k / (k - 1))
                    r = max((P_back / P).m_as(""), r_crit)
                    R = R_UNIV / PropsSI("M", name) * u.J / (u.kg * u.K)
                    flow_func = r ** (2 / k) - r ** ((k + 1) / k)
                    G = P * (2 * k / (k - 1) / (R * T) * flow_func) ** 0.5
                    A = 1 * u.kg / u.s / (K_d * G)
                    fluid = ctb.ThermState(name, P=P, T=T)
                    A_calc = ctb.A_relief_API(1 * u.kg / u.s, fluid, P_back=P_back)
                    self.assertApproxEqual(A.to(u.inch**2), A_calc, 0.005)

    def test_API_correction_factors(self):
        """API 520: the area is divided by K_b*K_c, below critical flow by K_c."""
        fluid = ctb.ThermState("nitrogen", P=10 * u.bar, T=300 * u.K)
        m_dot = 1 * u.kg / u.s
        A = ctb.A_relief_API(m_dot, fluid)
        A_calc = ctb.A_relief_API(m_dot, fluid, K_b=0.8, K_c=0.9)
        self.assertApproxEqual(A / (0.8 * 0.9), A_calc, uncertainty=1e-6)
        A = ctb.A_relief_API(m_dot, fluid, P_back=8 * u.bar)
        A_calc = ctb.A_relief_API(m_dot, fluid, P_back=8 * u.bar, K_c=0.9)
        self.assertApproxEqual(A / 0.9, A_calc, uncertainty=1e-6)

    @known_defect("REL-30")
    def test_API_back_pressure_correction_subcritical(self):
        """A balanced valve that loses capacity (K_b < 1) needs a larger area.

        Nitrogen at 97.2 psi against 77.2 psi. The size of the correction is
        not tested; an exception is accepted as well.
        """
        fluid = ht.ThermState("nitrogen", P=97.2 * u.psi, T=300 * u.K)
        args = dict(m_dot=1 * u.kg / u.s, fluid=fluid, P_back=77.2 * u.psi)
        full = ht.A_relief_API(**args)
        try:
            corrected = ht.A_relief_API(**args, K_b=0.6)
        except ValueError:
            return
        self.assertGreater(corrected / full, 1.1)

    @known_defect("REL-2")
    def test_API_saturated_helium(self):
        """Saturated helium vapour at 15 psig against real-gas isentropic flow.

        The equation with the ambient k = 1.667 is 11.5 % below the direct
        integration (REL-8); with the real-gas k it is 33 % below.
        """
        P = Q_(15, u.psig)
        G = isentropic_flux("helium", P.m_as(u.Pa), ctb.P_NTP.m_as(u.Pa), "Q", 1)
        m_dot = 1 * u.kg / u.s
        A = m_dot / (0.975 * G * FLUX)
        A_calc = ctb.A_relief_API(m_dot, ctb.ThermState("helium", P=P, Q=1))
        self.assertApproxEqual(A.to(u.inch**2), A_calc, uncertainty=0.15)

    # The optimizer behind theta stops within about 1e-5 of the temperature,
    # because the function is flat at its maximum. A tolerance of 2e-5 (0.2 mK)
    # is the tightest that the method supports. Below critical pressure theta is
    # the saturation temperature and no optimizer is involved.
    def test_theta(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=1 * u.bar, Q=0.5)
        self.assertApproxEqual(4.20982594 * u.K, ctb.cga.theta(fluid), uncertainty=1e-6)
        # Supercritical test
        fluid.update_kw(P=20 * u.bar, T=10 * u.K)
        self.assertApproxEqual(11.9574303 * u.K, ctb.cga.theta(fluid), uncertainty=2e-5)

    def test_theta_is_maximum(self):
        """Above critical pressure theta maximizes v**0.5/(v*(dh/dv)_P), CGA S-1.3.

        Evaluated with CoolProp directly in steps of 0.02 K.
        """
        for name, P, T_low in (("helium", 20e5, 6), ("hydrogen", 20e5, 34)):
            with self.subTest(fluid=name):

                def relief_function(T):
                    state = ("P", P, "T", T, name)
                    v = 1 / PropsSI("Dmass", *state)
                    dh_drho = PropsSI("d(Hmass)/d(Dmass)|P", *state)
                    return v**0.5 / (-dh_drho / v)

                T_max = max((T_low + 0.02 * i for i in range(500)), key=relief_function)
                fluid = ctb.ThermState(name, P=P * u.Pa, T=300 * u.K)
                T_calc = ctb.cga.theta(fluid).m_as(u.K)
                self.assertAlmostEqual(T_max, T_calc, delta=0.03)

    @known_defect("REL-12")
    def test_theta_warm_gas(self):
        """Below critical pressure theta is the saturation temperature.

        It depends on the pressure only, not on the vessel temperature.
        """
        fluid = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        T_sat = PropsSI("T", "P", 5e5, "Q", 0, "nitrogen") * u.K
        self.assertApproxEqual(T_sat, ctb.cga.theta(fluid), uncertainty=1e-4)

    # The factor 1.1 is applied to absolute pressure here: 0.909 bar -> 1 bar.
    # REL-9: this test has to change if decision D6 is for gauge pressure.
    def test_calculate_fluid_FR(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=0.9090909090909091 * u.bar, Q=0.5)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertApproxEqual(4.20982594 * u.K, fluid_FR.T, uncertainty=1e-6)
        # Supercritical test
        fluid.update_kw(P=18.18181818181818 * u.bar, T=10 * u.K)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertApproxEqual(11.9574303 * u.K, fluid_FR.T, uncertainty=2e-5)

    def test_fluid_FR_state(self):
        """Flow-rating state: saturated vapour, above critical pressure theta.

        Both at the flow-rating pressure. With saturated liquid instead of
        vapour the required capacity would be 2 to 4 times low.
        """
        liquid = ctb.ThermState("nitrogen", P=5 * u.bar, Q=0)
        supercritical = ctb.ThermState("nitrogen", P=40 * u.bar, T=300 * u.K)
        for fluid in (liquid, supercritical):
            for factor in (0, 0.21):
                with self.subTest(P=fluid.P, factor=factor):
                    P_FR = ctb.cga.P_FR(fluid.P, factor=factor).m_as(u.Pa)
                    fluid_FR = ctb.cga.calculate_fluid_FR(fluid, factor=factor)
                    self.assertApproxEqual(P_FR, fluid_FR.P.m_as(u.Pa), 1e-6)
                    second = ("Q", 1)
                    if fluid is supercritical:
                        warm = ctb.ThermState("nitrogen", P=P_FR * u.Pa, T=300 * u.K)
                        second = ("T", ctb.cga.theta(warm).m_as(u.K))
                    rho = PropsSI("Dmass", "P", P_FR, *second, "nitrogen")
                    self.assertApproxEqual(rho, fluid_FR.Dmass.m_as("kg/m^3"), 1e-3)

    @known_defect("REL-12")
    def test_fluid_FR_warm_gas(self):
        """Warm gas below critical pressure is rated as saturated vapour."""
        fluid = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid, factor=0)
        rho = PropsSI("Dmass", "P", 5e5, "Q", 1, "nitrogen")
        self.assertApproxEqual(rho, fluid_FR.Dmass.m_as("kg/m^3"), 1e-3)

    def test_P_FR(self):
        """Flow-rating pressure in the cases that do not depend on REL-9.

        No overpressure returns the set pressure. At 5000 psig, 10 % of absolute
        and 10 % of gauge pressure agree within 0.03 %.
        """
        P_set = Q_(100, u.psig)
        self.assertApproxEqual(P_set, ctb.cga.P_FR(P_set, factor=0), uncertainty=1e-6)
        P_FR = ctb.cga.P_FR(Q_(5000, u.psig))
        self.assertApproxEqual(5500, P_FR.m_as(u.psig), uncertainty=1e-3)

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
            # The table holds averages up to 328 K (130 degF), the temperature
            # without fire. They agree within 0.4 %.
            Cp_calc = ctb.cga._average_spec_heat(fluid, condition=None)
            self.assertApproxEqual(Cp, Cp_calc, 0.01)

    def test_average_spec_heat_enthalpy(self):
        """The average Cp at constant pressure is the enthalpy rise per kelvin.

        Up to 328 K, with fire up to 922 K or 1192 K (REL-13, decision D5).
        """
        P, T_1 = 5e5, 100

        def average(T_hot):
            dh = PropsSI("Hmass", "P", P, "T", T_hot, "nitrogen") - PropsSI(
                "Hmass", "P", P, "T", T_1, "nitrogen"
            )
            return dh / (T_hot - T_1)

        fluid = ctb.ThermState("nitrogen", P=P * u.Pa, T=T_1 * u.K)
        Cp = ctb.cga._average_spec_heat(fluid, condition=None).m_as(J_KGK)
        self.assertApproxEqual(average(328), Cp, uncertainty=1e-5)
        Cp = ctb.cga._average_spec_heat(fluid, condition="fire").m_as(J_KGK)
        error = min(abs(Cp / average(T_hot) - 1) for T_hot in (922, 1192))
        self.assertLess(error, 1e-5)

    def _inlet_temp(self, L, condition=None, NPS=1, m_dot=100 * u.g / u.s):
        """Inlet temperature in K for saturated argon at 2 bar."""
        fluid = ctb.ThermState("argon", P=2 * u.bar, Q=0)
        pipe = ctb.piping.Pipe(NPS, L=L)
        T = ctb.cga.calculate_inlet_temp(fluid, m_dot, pipe, condition=condition)
        return T.m_as(u.K)

    def test_calculate_inlet_temp(self):
        """The gas warms up along the pipe and ends at the hot temperature.

        328 K (130 degF) without fire. With fire it is 922 K or 1192 K; which
        value CGA gives is open (REL-13).
        """
        temps = [self._inlet_temp(L) for L in (10 * u.m, 100 * u.m, 1e4 * u.m)]
        self.assertEqual(temps, sorted(temps))
        self.assertApproxEqual(328, temps[-1], uncertainty=2e-3)
        T_fire = self._inlet_temp(1e4 * u.m, condition="fire")
        self.assertLess(min(abs(T_fire - T_hot) for T_hot in (922, 1192)), 2)

    def test_inlet_temp_scaling(self):
        """Only the outer pipe surface per unit of flow matters, D*L/m_dot.

        Outside diameters: NPS 1 is 1.315 inch, NPS 4 is 4.5 inch.
        """
        T = self._inlet_temp(100 * u.m)
        double = self._inlet_temp(200 * u.m, m_dot=0.2 * u.kg / u.s)
        self.assertApproxEqual(T, double, uncertainty=1e-6)
        wide = self._inlet_temp(100 * 1.315 / 4.5 * u.m, NPS=4)
        self.assertApproxEqual(T, wide, uncertainty=1e-6)

    def test_inlet_temp_heat_transfer(self):
        """Where U*pi*D*L = m_dot*Cp, the difference to T_hot is down to 1/e.

        134.8 and 1285 in the package are pi*U in kJ/(hr*m2*K) for U = 2.1 and,
        with fire, 20 BTU/(hr*ft2*degF); not yet checked against CGA S-1.3. At
        this length e*x and e**x are equal, so the test holds before and after
        REL-1. It also allows both answers to REL-13: 922 K or 1192 K, and the
        average Cp to either temperature (0.6 % in the result).
        """
        T_1 = PropsSI("T", "P", 2e5, "Q", 1, "argon")
        h_1 = PropsSI("Hmass", "P", 2e5, "Q", 1, "argon")
        for condition, U, hot in ((None, 2.1, (328,)), ("fire", 20, (922, 1192))):
            U = U * u.BTU / (u.hr * u.ft**2 * u.delta_degF)
            errors = []
            for T_hot in hot:
                h_hot = PropsSI("Hmass", "P", 2e5, "T", T_hot, "argon")
                Cp = (h_hot - h_1) / (T_hot - T_1) * J_KGK
                L = 0.1 * u.kg / u.s * Cp / (U * math.pi * 1.315 * u.inch)
                T = self._inlet_temp(L.to(u.m), condition=condition)
                errors.append(abs(T / (T_hot - (T_hot - T_1) / math.e) - 1))
            with self.subTest(condition=condition):
                self.assertLess(min(errors), 0.01)

    @known_defect("REL-1")
    def test_inlet_temp_short_pipe(self):
        """A pipe of nearly zero length does not change the temperature."""
        T_sat = PropsSI("T", "P", 2e5, "Q", 1, "argon")
        self.assertApproxEqual(T_sat, self._inlet_temp(1e-6 * u.m), uncertainty=1e-3)

    @known_defect("REL-1")
    def test_inlet_temp_range(self):
        """The result lies between relief and hot temperature for any length."""
        T_sat = PropsSI("T", "P", 2e5, "Q", 1, "argon")
        for L in (0.1, 1, 10):
            T = self._inlet_temp(L * u.m)
            self.assertGreaterEqual(T, T_sat - 1e-3)
            self.assertLessEqual(T, 328)

    def _air_flow(self, heat, name, P):
        """Air flow (ft3/min) through the orifice that relieves a heat input.

        Evaporated mass flow W = q/L. The same orifice passes air in proportion
        to (M/(Z*T))**0.5, since nitrogen and air have the same k. Free air at
        60 degF and 14.7 psia: 0.0764 lb/ft3, M = 28.97.
        """

        def sat(prop, Q):
            return PropsSI(prop, "P", P.m_as(u.Pa), "Q", Q, name)

        latent = (sat("Hmass", 1) - sat("Hmass", 0)) * u.J / u.kg
        if P.m_as(u.Pa) >= 0.4 * PropsSI("Pcrit", name):
            # The vapour also fills the volume left by the liquid.
            latent /= 1 - sat("Dmass", 1) / sat("Dmass", 0)
        W = (heat / latent).m_as(u.lb / u.min)
        ZTM = sat("Z", 1) * sat("T", 1) * 1.8 / (sat("M", 1) * 1e3)
        return W / 0.0764 * (ZTM / (520 / 28.97)) ** 0.5 * u.ft**3 / u.min

    def test_fire_liq_req_flow(self):
        """CGA fire capacity against an energy balance.

        Heat input 34500*F*A**0.82 BTU/hr with A in ft2, API 521. The method
        for the latent heat changes at 40 % of critical pressure, 13.6 bar.
        """
        F, A = 0.3, 100
        heat = 34500 * F * A**0.82 * u.BTU / u.hr
        area = (A * u.ft**2).to(u.m**2)
        for P in (2 * u.bar, 13 * u.bar, 15 * u.bar, 20 * u.bar):
            with self.subTest(P=P):
                fluid_FR = ctb.ThermState("nitrogen", P=P, Q=1)
                Q_a = ctb.relief.fire_liq_req_flow(fluid_FR, area, F=F)
                expected = self._air_flow(heat, "nitrogen", P)
                self.assertApproxEqual(expected, Q_a, uncertainty=0.01)

    def test_insul_prim_req_flow(self):
        """CGA capacity for lost vacuum against an energy balance.

        Heat input U*A*(590 degR - T): ambient at 130 degF. F is a plain factor.
        """
        U = 3 * u.W / (u.m**2 * u.K)
        A = 10 * u.m**2
        for P in (2 * u.bar, 20 * u.bar):
            with self.subTest(P=P):
                fluid_FR = ctb.ThermState("nitrogen", P=P, Q=1)
                heat = U * A * (590 * u.degR - fluid_FR.T.to(u.degR))
                Q_a = ctb.relief.insul_prim_req_flow(fluid_FR, U, A, F=1.2)
                expected = 1.2 * self._air_flow(heat, "nitrogen", P)
                self.assertApproxEqual(expected, Q_a, uncertainty=0.01)

    @staticmethod
    def _helium_FR(P):
        """Helium at theta, for pressures above critical (2.28 bar)."""
        fluid = ctb.ThermState("helium", P=P, T=300 * u.K)
        fluid.update_kw(P=P, T=ctb.cga.theta(fluid))
        return fluid

    def test_G_i_conservative_helium(self):
        """The fixed helium value is not below the calculated one.

        Checked at 1 bar and 10 bar only; see REL-24 for 2.3 bar to 2.4 bar.
        """
        saturated = ctb.ThermState("helium", P=1 * u.bar, Q=1)
        for fluid_FR in (saturated, self._helium_FR(10 * u.bar)):
            G_i = ctb.cga.G_i(fluid_FR, conservative=False)
            self.assertGreater(G_i, 0)
            self.assertGreaterEqual(ctb.cga.G_i(fluid_FR), G_i)

    def test_G_i_helium_default(self):
        """Helium gets one fixed value by default, also in the capacity.

        It is the largest calculated value, found just above critical pressure:
        52.7 at 2.4 bar.
        """
        U, A = 1 * u.W / (u.m**2 * u.K), 1 * u.m**2
        G_max = ctb.cga.G_i(self._helium_FR(2.4 * u.bar), conservative=False)
        saturated = ctb.ThermState("helium", P=1 * u.bar, Q=1)
        for fluid_FR in (saturated, self._helium_FR(10 * u.bar)):
            G_i = ctb.cga.G_i(fluid_FR)
            self.assertApproxEqual(G_max, G_i, uncertainty=0.03)
            Q_a = ctb.relief.insul_prim_req_flow(fluid_FR, U, A)
            Q_calc = ctb.relief.insul_prim_req_flow(fluid_FR, U, A, conservative=False)
            G_calc = ctb.cga.G_i(fluid_FR, conservative=False)
            self.assertApproxEqual(G_i / G_calc, (Q_a / Q_calc).m_as(""), 1e-6)

    def test_factor_F(self):
        """F = (Zi*Ti/(Z*T))**0.5, CGA S-1.3 6.1.4: 2**0.5 for a gas at 2*T.

        At equal pressure this is the root of the density ratio, for any gas.
        """
        cold = ctb.ThermState("nitrogen", P=20 * u.bar, Q=1)
        hot = ctb.ThermState("nitrogen", P=20 * u.bar, T=200 * u.K)
        rho_cold = PropsSI("Dmass", "P", 20e5, "Q", 1, "nitrogen")
        rho_hot = PropsSI("Dmass", "P", 20e5, "T", 200, "nitrogen")
        F = (rho_cold / rho_hot) ** 0.5
        self.assertApproxEqual(F, ctb.relief.F(cold, hot), uncertainty=1e-5)
        cold = ctb.ThermState("nitrogen", P=1 * u.bar, T=300 * u.K)
        hot = ctb.ThermState("nitrogen", P=1 * u.bar, T=600 * u.K)
        self.assertApproxEqual(2**0.5, ctb.relief.F(cold, hot), uncertainty=1e-3)
        self.assertApproxEqual(1, ctb.relief.F(cold, cold), uncertainty=1e-9)
        with self.assertRaises(TypeError):
            ctb.relief.F(cold, ctb.ThermState("argon", P=1 * u.bar, T=300 * u.K))


class DischargeTest(ApproxTestCase):
    """Discharge through nozzles and orifices"""

    def test_crit_discharge_m_dot(self):
        """White, Fluid Mechanics, eq. 9.46: m = f(k)*P*A/(R*T)**0.5.

        API 520 has Z*T instead of T for a real gas; Z = 0.88 for the nitrogen.
        """
        A = 1 * u.cm**2
        cases = (
            ("air", 1.4, 2 * u.bar, 300 * u.K),
            ("helium", 5 / 3, 2 * u.bar, 300 * u.K),
            ("nitrogen", 1.4, 20 * u.bar, 150 * u.K),
        )
        for name, k, P, T in cases:
            with self.subTest(fluid=name):
                R = R_UNIV / PropsSI("M", name) * u.J / (u.kg * u.K)
                Z = PropsSI("Z", "P", P.m_as(u.Pa), "T", T.m_as(u.K), name)
                m_dot = choked_factor(k) * P * A / (Z * R * T) ** 0.5
                m_dot = m_dot.to(u.g / u.s)
                fluid = ctb.ThermState(name, P=P, T=T)
                m_calc = ctb.relief.crit_discharge_m_dot(fluid, A)
                self.assertApproxEqual(m_dot, m_calc, uncertainty=3e-3)

    @known_defect("REL-16")
    def test_crit_discharge_m_dot_steam(self):
        """Superheated steam, 10 bar and 250 degC, against isentropic flow.

        The ideal-gas equation with k = 1.33 of steam is within 1 %; the package
        takes k of liquid water at 20 degC and is 9 % low.
        """
        T = 523.15
        G = isentropic_flux("water", 10e5, 4e5, "T", T)
        fluid = ctb.ThermState("water", P=10 * u.bar, T=T * u.K)
        m_calc = ctb.relief.crit_discharge_m_dot(fluid, 1 * u.m**2)
        self.assertApproxEqual(G * u.kg / u.s, m_calc, uncertainty=0.04)

    def test_PRV_flow(self):
        """The old helper warns and applies the coefficient to critical flow."""
        fluid = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        A = 2 * u.cm**2
        with self.assertWarns(DeprecationWarning):
            m_calc = ctb.PRV_flow(A, 0.8, fluid)
        R = R_UNIV / PropsSI("M", "nitrogen") * u.J / (u.kg * u.K)
        m_dot = 0.8 * choked_factor(1.4) * fluid.P * A / (R * fluid.T) ** 0.5
        self.assertApproxEqual(m_dot.to(u.g / u.s), m_calc, uncertainty=3e-3)

    def test_nozzle_flux(self):
        """Critical flux against the maximum of an isentropic energy balance."""
        cases = (
            ("nitrogen", 10e5, "T", 300),
            ("helium", 1.8e5, "Q", 1),
            ("helium", 10e5, "T", 10),
            ("nitrogen", 5e5, "Q", 0),
        )
        for name, P, key, value in cases:
            with self.subTest(fluid=name, P=P, **{key: value}):
                fluid = ctb.ThermState(name)
                fluid.update_si("P", P, key, value)
                # The maximum is at about half the inlet pressure or above.
                P_low = max(ctb.P_NTP.m_as(u.Pa), 0.4 * P)
                G = isentropic_flux(name, P, P_low, key, value)
                G_calc = ctb.relief.G_nozzle(fluid)
                self.assertApproxEqual(G * FLUX, G_calc, uncertainty=2e-3)

    @known_defect("REL-21")
    def test_nozzle_flux_subsonic(self):
        """Below critical flow the largest flux is at the outlet pressure.

        Rounding decides if the last step counts, so one pressure is not enough.
        """
        P_out = ctb.P_NTP
        for P in (1.03, 1.04, 1.05, 1.06, 1.07, 1.08, 1.09, 1.1):
            fluid = ctb.ThermState("nitrogen", P=P * u.bar, T=300 * u.K)
            G = isentropic_flux("nitrogen", P * 1e5, P_out.m_as(u.Pa), "T", 300)
            G_calc = ctb.relief.G_nozzle(fluid, P_out)
            self.assertApproxEqual(G * FLUX, G_calc, uncertainty=1e-3)

    @known_defect("REL-3")
    def test_nozzle_flux_without_properties(self):
        """When no property can be calculated there is no flux to return.

        CoolProp 8.0 does this for saturated liquid air; the probe repeats it
        for any CoolProp version. The present result is a flux of zero.
        """
        fluid = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        probe = ProbeState(fluid, P_min=6 * u.bar)
        with self.assertRaises((ValueError, RuntimeError)):
            ctb.relief.G_nozzle(probe, n_steps=10)

    @known_defect("REL-14")
    def test_nozzle_flux_equal_pressures(self):
        """No flow, and no endless loop, without a pressure difference.

        The outlet is one rounding step below the inlet, as happens when a state
        is set at the outlet pressure.
        """
        fluid = ctb.ThermState("nitrogen", P=2 * u.bar, T=300 * u.K)
        P_out = math.nextafter(fluid.P.m_as(u.Pa), 0) * u.Pa
        G_calc = ctb.relief.G_nozzle(ProbeState(fluid), P_out, n_steps=10)
        self.assertAlmostEqual(0, G_calc.m_as(FLUX), delta=1e-3)

    def test_equiv_orifice_ID(self):
        """Incompressible orifice: m = 0.61*A*(2*rho*dP)**0.5.

        Water at 300 K (996.6 kg/m3) and, with the default air at 1.204 kg/m3, a
        pressure drop small enough for the equation to hold.
        """
        water = ctb.ThermState("water", P=2 * u.bar, T=300 * u.K)
        cases = (
            (1 * u.kg / u.s, 1 * u.bar, 996.6 * u.kg / u.m**3, {"fluid": water}),
            (1 * u.g / u.s, 100 * u.Pa, 1.204 * u.kg / u.m**3, {}),
        )
        for m_dot, dP, rho, kwargs in cases:
            with self.subTest(m_dot=m_dot):
                D = ctb.relief.equiv_orifice_ID(m_dot, dP, **kwargs)
                m_calc = 0.61 * math.pi * D**2 / 4 * (2 * rho * dP) ** 0.5
                self.assertApproxEqual(m_dot, m_calc, uncertainty=1e-3)


class ReliefFacadeTest(unittest.TestCase):
    def test_relief_exports_legacy_helpers(self):
        self.assertIs(ctb.relief.A_relief_API, ctb.A_relief_API)
        self.assertIs(ctb.relief.P_FR, ctb.cga.P_FR)
        self.assertIs(ctb.relief.G_nozzle, ctb.piping.G_nozzle)
