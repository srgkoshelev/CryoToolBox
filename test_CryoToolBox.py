import CryoToolBox as ctb
from CryoToolBox.cp_wrapper import (
    BranchSelectionNotImplementedError,
    CryoToolBoxFutureWarning,
    _HAS_QMASS,
)
from CryoToolBox import odh
import pprint
import unittest
import doctest
import warnings
from math import inf, pi, sin, sqrt, tan
from unittest.mock import MagicMock

pp = pprint.PrettyPrinter()

warnings.filterwarnings(
    "ignore",
    category=CryoToolBoxFutureWarning,
)


def setUpModule():
    warnings.simplefilter("ignore", CryoToolBoxFutureWarning)


ht = ctb
u = ht.ureg
Q_ = ht.Q_


def _legacy_compressibility_factor(state):
    """Calculate compressibility using the pre-native CTB formula."""
    if state.backend == "HEPROP":
        return state._AbstractState.compressibility_factor()
    return (
        state.P * state.molar_mass / (state.Dmass * state.gas_constant * state.T)
    ).m_as(u.dimensionless)


def _legacy_copy(state):
    """Copy a state using the former T/Smass reconstruction."""
    temp_state = ht.ThermState(state.name, backend=state.backend)
    if state.Dmass != -inf * u.kg / u.m**3:
        temp_state.update_kw(T=state.T, Smass=state.Smass)
    return temp_state


def _legacy_latent_heat(state):
    """Calculate latent heat using the former copied-state flash."""
    if not (0 <= state.Q <= 1):
        raise ValueError(f"Latent heat is undefined for Q={state.Q}, {state}.")
    temp_state = _legacy_copy(state)
    temp_state.update_kw(P=state.P, Q=1)
    return temp_state.Hmass - state.Hmass


def _legacy_P_sat(state):
    """Calculate saturation pressure using the former copied-state flash."""
    temp_state = _legacy_copy(state)
    temp_state.update_kw(T=state.T, Q=0)
    return temp_state.P


def _legacy_T_sat(state):
    """Calculate saturation temperature using the former copied-state flash."""
    temp_state = _legacy_copy(state)
    temp_state.update_kw(P=state.P, Q=0)
    return temp_state.T


def _legacy_gamma(state):
    """Calculate gamma at NTP using the former copied-state path."""
    temp_state = _legacy_copy(state)
    temp_state.update_kw(P=ht.P_NTP, T=ht.T_NTP)
    return temp_state.Cpmass / temp_state.Cvmass


def load_tests(loader, tests, ignore):
    """
    Load unit tests and doctests with ellipsis support.

    This function is automatically called by unittest when discovering tests.
    It adds doctests from the ctb.piping module with ellipsis directive enabled.
    """
    # Add doctests with ellipsis and other useful flags
    tests.addTests(
        doctest.DocTestSuite(
            ctb.piping,
            optionflags=doctest.ELLIPSIS
            | doctest.NORMALIZE_WHITESPACE
            | doctest.IGNORE_EXCEPTION_DETAIL,
        )
    )
    return tests


def _backend_available(fluid, backend, **state_parameters):
    """Return True when an optional backend can be initialized for tests."""
    try:
        ctb.ThermState(fluid, backend=backend, **state_parameters)
        return True
    except Exception:
        return False


# Checking if optional backends work to run the tests
skip_RP_test = not _backend_available(
    "helium",
    "REFPROP",
    P=1 * u.bar,
    T=ctb.T_NTP,
)
skip_HP_test = not _backend_available(
    "helium",
    "HEPROP",
    T=300 * u.K,
    P=1 * u.bar,
)


@unittest.skipIf(skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests.")
class RefPropTest(unittest.TestCase):
    """Verify fluid properties are calculated accurately.

    Tests borrowed from pyrefprop package.
    """

    criteria = 0.00001  # NIST acceptance criteria

    def assertNIST(self, nist, calc, criteria=None):
        criteria = criteria or self.criteria
        assert abs(nist - calc) / nist < criteria, (
            f"Calculated value {calc} is not within {criteria:%} of NIST value "
            + f"{nist}"
        )

    # def test_air(self):
    #     fluid = ht.ThermState('air', backend='REFPROP')
    #     self.assertNIST(28.958600656, fluid.M)
    # TODO Check why different values

    def test_argon(self):
        fluid = ht.ThermState("argon", backend="REFPROP")
        P = 2 * 1000 * u.kPa
        D = 15 / fluid.M * u.mol / u.L
        fluid.update_kw(P=P, Dmolar=D)
        self.assertNIST(637.377588657857, fluid.T.to(u.K).magnitude)

    def test_r134a(self):
        fluid = ht.ThermState("r134a", backend="REFPROP")
        T = 400 * u.K
        D = 50 / fluid.M * u.mol / u.L
        fluid.update_kw(T=T, Dmolar=D)
        self.assertNIST(1.45691892789737, fluid.P.to(u.kPa).magnitude / 1000)

    def test_oxygen(self):
        fluid = ht.ThermState("oxygen", backend="REFPROP")
        T = 100 * u.K
        P = 1000 * u.kPa
        fluid.update_kw(T=T, P=P)
        self.assertNIST(153.886680663753, fluid.viscosity.to(u.uPa * u.s).magnitude)

    def test_nitrogen(self):
        fluid = ht.ThermState("nitrogen", backend="REFPROP")
        T = 100 * u.K
        fluid.update_kw(T=T, Q=0)
        self.assertNIST(
            100.111748964945, fluid.conductivity.to(u.W / (u.m * u.K)).magnitude * 1000
        )

    # TODO Check why different values
    # def test_air_density(self):
    #     fluid = ht.ThermState('air', backend='REFPROP')
    #     T = (((70 - 32) * 5 / 9) + 273.15) * u.K
    #     P = 14.7 / 14.50377377 * (10**5) / 1000 * u.kPa
    #     fluid.update_kw(P=P, T=T)
    #     self.assertNIST(0.0749156384666842,
    #                     fluid.Dmolar.to(u.mol/u.L).magnitude*fluid.M *
    #                     0.062427974)

    # def test_freon_mixture(self):
    #     fluid = ht.ThermState('R32&R125', backend='REFPROP')
    #     fluid.set_mole_fractions(0.3, 0.7)
    #     P = 10 * 1000 * u.kPa
    #     Smolar = 110 * u.J / (u.mol * u.K)
    #     fluid.update_kw(P=P, Smolar=Smolar)
    #     self.assertNIST(23643.993624382,
    #                     fluid.Hmolar.to(u.J/u.mol).magnitude)
    # TODO Figure out the issue with mixtures (possibly refprop_setref/ixflag thing)

    # def test_ethane_butane(self):
    #     fluid = ht.ThermState('ethane&butane', backend='REFPROP')
    #     fluid.set_mole_fractions(0.5, 0.5)
    #     Dmolar = 30 * 0.45359237 / 0.028316846592 / fluid.M * u.mol / u.L
    #     Hmolar = 283 * 1.05435026448889 / 0.45359237 * fluid.M * u.J / u.mol
    #     fluid.update_kw(Dmolar=Dmolar, Hmolar=Hmolar)
    #     self.assertNIST(298.431320311048,
    #                     fluid.T.to(u.degF).magnitude)
    # TODO Figure out the issue with mixtures (possibly refprop_setref/ixflag thing)

    # def test_ammonia_water(self):
    #     fluid = ht.ThermState('ammonia&water', backend='REFPROP')
    #     fluid.set_mole_fractions(0.4, 0.6)
    #     T = (((300 - 32) * 5 / 9) + 273.15) * u.K
    #     P = 10000 / 14.50377377 * (10**5) / 1000 * u.kPa
    #     fluid.update_kw(T=T, P=P)
    #     self.assertNIST(5536.79144924071,
    #                     fluid.speed_sound.to(u.m/u.s).magnitude *
    #                     1000 / 25.4 / 12)
    # TODO Check why the values are different

    # def test_octane(self):
    #     fluid = ht.ThermState('octane', backend='REFPROP')
    #     T = (100+273.15) * u.K
    #     fluid.update_kw(T=T, Q=0)
    #     self.assertNIST(319.167499870568,
    #                     fluid.latent_heat.to(u.J/u.g).magnitude)
    # TODO Check why the values are different

    # def test_R410A_mole_fraction(self):
    #     fluid = ht.ThermState('R410A.MIX', backend='REFPROP')
    #     self.assertNIST(0.697614699375863,
    #                     fluid.mole_fractions[0])

    # def test_R410A_mass_fraction(self):
    #     fluid = ht.ThermState('R410A.MIX', backend='REFPROP')
    #     self.assertNIST(0.5,
    #                     fluid.mass_fractions[0])


class CpWrapperTest(unittest.TestCase):
    def test_super_critical(self):
        fluid = ctb.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        self.assertTrue(fluid.is_super_critical)
        fluid.update_kw(T=6 * u.K, P=100 * u.bar)
        self.assertTrue(fluid.is_super_critical)
        fluid.update_kw(T=300 * u.K, P=100 * u.bar)
        self.assertTrue(fluid.is_super_critical)

    def test_phases(self):
        fluid = ctb.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        self.assertEqual(fluid.phase, 2)
        self.assertEqual(
            fluid.phase_str,
            "Supercritical gas (p < pc, T > Tc)",
        )
        fluid.update_kw(P=fluid.P, Q=0.5)
        self.assertEqual(fluid.phase, 6)
        self.assertEqual(
            fluid.phase_str,
            "Two-phase",
        )
        fluid.update_kw(P=fluid.P, T=2.5 * u.K)
        self.assertEqual(fluid.phase, 0)
        self.assertEqual(
            fluid.phase_str,
            "Subcritical liquid",
        )

    def test_latent_heat(self):
        liquid = ctb.ThermState("helium", P=1 * u.bar, Q=0)
        vapor = ctb.ThermState("helium", P=1 * u.bar, Q=1)
        two_phase = ctb.ThermState("helium", P=1 * u.bar, Q=0.5)
        L = vapor.Hmass - liquid.Hmass
        self.assertAlmostEqual(L, liquid.latent_heat, places=7)
        self.assertAlmostEqual(0 * u.J / u.g, vapor.latent_heat, places=7)
        self.assertAlmostEqual(0.5 * L, two_phase.latent_heat, places=7)
        super_critical = ctb.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        with self.assertRaises(ValueError):
            _ = super_critical.latent_heat

    def test_Q_and_Qmass_match_for_pure_and_isopure_fluids(self):
        for fluid_name in ("nitrogen", "helium", "water", "air", "R410A"):
            fluid = ctb.ThermState(fluid_name, P=1 * u.bar, Q=0.37)
            self.assertAlmostEqual(fluid.Q, 0.37)
            self.assertAlmostEqual(fluid.Qmass, fluid.Q)
            self.assertAlmostEqual(fluid.get_si("Q"), fluid.Q)
            self.assertAlmostEqual(fluid.get_si("Qmass"), fluid.Qmass)

    @unittest.skipUnless(_HAS_QMASS, "Qmass inputs require CoolProp 8.0.0+.")
    def test_Qmass_input_pairs(self):
        q_molar = ctb.ThermState("nitrogen", P=1 * u.bar, Q=0.4)
        q_mass = ctb.ThermState("nitrogen", P=1 * u.bar, Qmass=0.4)
        self.assertAlmostEqual(q_molar.T, q_mass.T)
        self.assertAlmostEqual(q_molar.Hmass, q_mass.Hmass)

    def test_update_with_guesses_stub(self):
        fluid = ctb.ThermState("water")
        with self.assertRaises(BranchSelectionNotImplementedError):
            fluid.update_with_guesses("Hmass", 1, "Q", 1, T_guess=470 * u.K)

    def test_get_si_and_update_si_use_coolprop_units(self):
        fluid = ctb.ThermState("nitrogen", P=500 * u.kPa, T=300 * u.K)
        fluid_si = ctb.ThermState("nitrogen")
        fluid_si.update_si("P", 500_000.0, "T", 300.0)
        self.assertAlmostEqual(500_000.0, fluid.get_si("P"))
        self.assertAlmostEqual(300.0, fluid.get_si("T"))
        self.assertAlmostEqual(fluid.get_si("Dmass"), fluid_si.get_si("Dmass"))
        self.assertAlmostEqual(fluid.get_si("Hmass"), fluid_si.get_si("Hmass"))

        fluid_ph = ctb.ThermState("nitrogen")
        fluid_ph.update_si("P", fluid.get_si("P"), "Hmass", fluid.get_si("Hmass"))
        self.assertAlmostEqual(fluid.get_si("T"), fluid_ph.get_si("T"))

    def test_native_wrappers_match_legacy_calculations(self):
        fluid = ctb.ThermState("nitrogen", P=200 * u.kPa, T=90 * u.K)
        self.assertAlmostEqual(
            _legacy_compressibility_factor(fluid),
            fluid.compressibility_factor,
            places=12,
        )
        self.assertLess(abs((_legacy_P_sat(fluid) - fluid.P_sat) / fluid.P_sat), 1e-5)
        self.assertLess(abs((_legacy_T_sat(fluid) - fluid.T_sat) / fluid.T_sat), 1e-5)

        two_phase = ctb.ThermState("nitrogen", P=200 * u.kPa, Q=0.25)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", CryoToolBoxFutureWarning)
            self.assertAlmostEqual(
                _legacy_latent_heat(two_phase),
                two_phase.latent_heat,
                places=7,
            )

    def test_gamma_returns_current_state_cp_ratio(self):
        fluid = ctb.ThermState("nitrogen", P=1 * u.bar, T=100 * u.K)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", CryoToolBoxFutureWarning)
            gamma = fluid.gamma
        self.assertTrue(
            any("gamma behavior changed" in str(item.message) for item in caught)
        )
        self.assertAlmostEqual(gamma, fluid.Cpmolar / fluid.Cvmolar)
        self.assertNotAlmostEqual(gamma, _legacy_gamma(fluid), places=3)
        standard_state = fluid.to_standard(conditions="NTP")
        standard_gamma = standard_state.Cpmolar / standard_state.Cvmolar
        self.assertAlmostEqual(standard_gamma, _legacy_gamma(fluid))


class FunctionsTest(unittest.TestCase):
    def assertApproxEqual(self, data, calc, uncertainty=0.1):
        if isinstance(data, u.Quantity):
            calc.ito(data.units)
        assert abs(data - calc) / data < uncertainty, (
            f"Calculated value {calc} is not within {uncertainty:.1%} of data "
            + f"value {data}"
        )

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

    def test_to_standard_flow(self):
        self.assertRaises(ValueError, ctb.to_standard_flow, 1 * u.inch, ctb.AIR)

    def test_theta(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=1 * u.bar, Q=0.5)
        self.assertAlmostEqual(4.20982594 * u.K, ctb.cga.theta(fluid))
        # Supercritical test
        fluid.update_kw(P=20 * u.bar, T=10 * u.K)
        self.assertApproxEqual(11.9574303 * u.K, ctb.cga.theta(fluid), uncertainty=1e-7)

    def test_calculate_fluid_FR(self):
        # Subcritical test
        fluid = ctb.ThermState("helium", P=0.9090909090909091 * u.bar, Q=0.5)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertAlmostEqual(4.20982594 * u.K, fluid_FR.T)
        # Supercritical test
        fluid.update_kw(P=18.18181818181818 * u.bar, T=10 * u.K)
        fluid_FR = ctb.cga.calculate_fluid_FR(fluid)
        self.assertApproxEqual(11.9574303 * u.K, fluid_FR.T, uncertainty=1e-7)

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


class PipingTest(unittest.TestCase):
    """Piping checks, mostly taken from textbooks."""

    def assertApproxEqual(self, expected, calculated, uncertainty=0.05):
        error = float(abs(expected - calculated) / expected)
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
        ht.piping.volume(piping)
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

    # def test_Crane_4_22(self):
    #     test_air = ht.ThermState('air', P=2.343*u.bar, T=40*u.degC)
    #     pipe = ht.piping.Pipe(1/2, SCH=80, L=3*u.m)
    #     piping = ht.piping.Piping(
    #         test_air,
    #         [pipe,
    #          ht.piping.Exit(pipe.ID)])
    #     Y = 0.76  # Taken from Crane; temporary stub
    #     flow = ht.to_standard_flow(piping.m_dot(), test_air) * Y
    #     # TODO Check this test (might have to do with subsonic flow)
    #     self.assertAlmostEqual(1.76, flow.to(u.m**3/u.min).magnitude)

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
        self.assertApproxEqual(55 * u.m, L1 - L2)
        self.assertApproxEqual(0.9 * u.m, L2 - L3)

    def test_White_9_11(self):
        Ma1 = 0.1
        Ma2 = 0.5
        P1 = 600 * u.kPa
        T1 = 450 * u.K
        fluid = ht.ThermState("air", P=P1, T=T1)
        k = fluid.gamma
        P2 = ht.piping.P_from_M(P1, Ma1, Ma2, k)
        self.assertApproxEqual(117 * u.kPa, P2)
        P02 = ht.piping.P_total(P2, Ma2, k)
        self.assertApproxEqual(139 * u.kPa, P02)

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

    def test_dP_isot_accepts_two_phase_state_with_real_solution(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, Q=0.18)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)

        dP = ctb.piping.dP_isot(100 * u.g / u.s, fluid, pipe)

        self.assertApproxEqual(0.377 * u.bar, dP.to(u.bar), uncertainty=0.01)

    def test_dP_isot_inverts_m_dot_isot_for_two_phase_state(self):
        fluid = ctb.ThermState("nitrogen", P=2.24 * u.bar, Q=0.18)
        pipe = ctb.piping.Pipe(1, SCH=10, L=1.09e3 * u.inch)
        P_out = 1 * u.bar
        m_dot = ctb.piping.m_dot_isot(fluid, pipe, P_out)

        dP = ctb.piping.dP_isot(m_dot, fluid, pipe)

        self.assertApproxEqual(fluid.P - P_out, dP, uncertainty=1e-6)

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
        air = ht.ThermState("air", P=300 * u.kPa, T=500 * u.K)
        self.assertApproxEqual(0.225, ht.piping.M_Klim(11, air.gamma))
        self.assertApproxEqual(0.2, ht.piping.M_Klim(14.533, air.gamma))
        self.assertApproxEqual(0.15, ht.piping.M_Klim(27.932, air.gamma))
        self.assertApproxEqual(0.17, ht.piping.M_Klim(21.115, air.gamma))
        self.assertApproxEqual(0.175, ht.piping.M_Klim(19.772, air.gamma))
        self.assertApproxEqual(0.1741, ht.piping.M_Klim(20, air.gamma))
        self.assertApproxEqual(1, ht.piping.M_Klim(0, air.gamma))

    def test_M_from_large_K(self):
        air = ht.ThermState("air", P=300 * u.kPa, T=500 * u.K)
        M = 1e-8
        K_lim = ht.piping.K_lim(M, air.gamma)
        self.assertApproxEqual(M, ht.piping.M_Klim(K_lim, air.gamma), uncertainty=1e-6)

    def test_m_dot_adiab_brackets_low_pressure_drop(self):
        helium = ht.ThermState("helium", T=ctb.T_NTP, P=5 * u.bar)
        pipe = ht.piping.Pipe(4, SCH=10, L=100 * u.m)
        m_dot = ht.piping.m_dot_adiab(helium, pipe, P_out=4 * u.bar, state="static")
        self.assertApproxEqual(0.8739 * u.kg / u.s, m_dot, uncertainty=0.001)

    def test_m_dot_adiab_returns_choked_flow_when_outlet_pressure_is_below_limit(self):
        air = ht.ThermState("air", T=300 * u.K, P=200 * u.kPa)
        pipe = ht.piping.Tube(1 * u.cm, L=1 * u.m)
        m_dot = ht.piping.m_dot_adiab(air, pipe, P_out=50 * u.kPa, state="static")
        dP = ht.piping.dP_adiab(m_dot, air, pipe, state="static")
        self.assertGreater(air.P - dP, 50 * u.kPa)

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

    # TODO Add Crane examples: 4-22 (may need Y implementation),
    # 4-20, 4-19, 4-18, 4-16, 4-12?, 4-10?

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
        piping = [ctb.piping.Pipe(1 / 2, L=100 * u.m)]
        # Execution below should not produce an error
        # despite process not being physical
        ctb.piping.dP_incomp(m_dot, fluid, piping)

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
        """
        Test the conversion functions between Cv and Kv.

        This test verifies that:

        1. Converting Cv (value 1) to Kv using Cv_to_Kv returns approximately 0.86,
            within a relative error tolerance of 1e-2.
        2. Converting Cv to Kv and then back to Cv (using Kv_to_Cv) returns the original Cv,
            with a relative difference less than 1e-6.

        Raises
        ------
        AssertionError
            If either conversion does not meet the specified tolerance levels.

        Notes
        -----
        The test relies on the correct implementation of Cv_to_Kv and Kv_to_Cv.
        """
        Cv = 1
        computed_Kv = ctb.piping.Cv_to_Kv(Cv)
        expected_Kv = 0.86
        rel_error_Kv = abs((computed_Kv - expected_Kv) / expected_Kv)
        self.assertLess(
            rel_error_Kv,
            1e-2,
            msg=f"Expected Kv ~ {expected_Kv}, but got {computed_Kv} with relative error {rel_error_Kv}",
        )

        Cv_converted = ctb.piping.Kv_to_Cv(computed_Kv)
        rel_error_Cv = abs((Cv_converted - Cv) / Cv)
        self.assertLess(
            rel_error_Cv,
            1e-6,
            msg=f"Round-trip conversion error is {rel_error_Cv}, which exceeds 1e-6",
        )


class CPWrapperTest(unittest.TestCase):
    """Test for additional methods of ThermState class"""

    def test_copy(self):
        """Minimal test of copy method"""
        test_state = ht.ThermState("nitrogen")
        test_state.update_kw(T=300 * u.K, P=1 * u.MPa)
        test_state_copy = test_state.copy()
        self.assertAlmostEqual(test_state.T, test_state_copy.T)
        self.assertAlmostEqual(test_state.P, test_state_copy.P)
        self.assertAlmostEqual(test_state.Dmass, test_state_copy.Dmass)

        twophase = ht.ThermState("nitrogen", P=2 * u.bar, Q=0.4)
        twophase_copy = twophase.copy()
        self.assertAlmostEqual(twophase.P, twophase_copy.P)
        self.assertAlmostEqual(twophase.Q, twophase_copy.Q)
        self.assertAlmostEqual(twophase.Hmass, twophase_copy.Hmass)

        legacy_copy = _legacy_copy(test_state)
        # The legacy T/Smass inverse flash varies at roundoff scale across
        # CoolProp builds, so compare its reconstructed state relatively.
        for property_name in ("T", "P"):
            expected = getattr(test_state, property_name)
            calculated = getattr(legacy_copy, property_name)
            relative_error = abs((calculated - expected) / expected)
            self.assertLess(relative_error, 1e-10, property_name)

    def test_standard(self):
        for conditions, pressure, temperature in (
            ("NTP", ht.P_NTP, ht.T_NTP),
            ("MSC", ht.P_MSC, ht.T_MSC),
            ("STD", ht.P_STD, ht.T_STD),
        ):
            standard = ht.AIR.to_standard(conditions=conditions)
            self.assertAlmostEqual(pressure, standard.P)
            self.assertAlmostEqual(temperature, standard.T)

    def test_str(self):
        argon = ctb.ThermState("argon", P=ctb.P_NTP, T=ctb.T_NTP)
        self.assertEqual("argon at T: 293 K and P: 1.01 bar", argon.__str__())
        argon.update_kw(P=argon.P, Q=0)
        self.assertEqual("saturated argon liquid at P: 1.01 bar", argon.__str__())
        argon.update_kw(P=argon.P, Q=1)
        self.assertEqual("saturated argon vapor at P: 1.01 bar", argon.__str__())
        argon.update_kw(P=argon.P, Q=0.5)
        self.assertEqual("argon at P: 1.01 bar and Q: 0.50", argon.__str__())


class ODHTest(FunctionsTest):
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


class Nu_test(FunctionsTest):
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
            # Check for eps
            # Check for c

    def test_pipe(self):
        pipes = [
            (1, 10, 1.315 * u.inch, 0.109 * u.inch),
            (1, 40, 1.315 * u.inch, 0.133 * u.inch),
        ]
        # Check for proper error on non-existent schedules
        for D, SCH, OD, wall in pipes:
            pipe = ht.piping.Pipe(D, SCH=SCH)
            self.assertEqual(pipe.OD, OD)
            self.assertEqual(pipe.wall, wall)
            ID = OD - wall * 2
            self.assertEqual(pipe.ID, ID)
            A = pi * ID**2 / 4
            self.assertEqual(pipe.area, A)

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


class ReliefFacadeTest(unittest.TestCase):
    def test_relief_exports_legacy_helpers(self):
        self.assertIs(ctb.relief.A_relief_API, ctb.A_relief_API)
        self.assertIs(ctb.relief.P_FR, ctb.cga.P_FR)
        self.assertIs(ctb.relief.G_nozzle, ctb.piping.G_nozzle)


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


@unittest.skipIf(skip_HP_test, "Heprop failed to initialize, skipping Heprop tests.")
class Heprop(unittest.TestCase):
    reference_offset_properties = {
        "Smolar",
        "Smass",
        "Hmolar",
        "Hmass",
    }

    comparable_properties = {
        "T_critical": 0.01,
        "P_critical": 0.01,
        "Dmolar_critical": 0.05,
        "Dmass_critical": 0.05,
        "T": 0.001,
        "P": 0.001,
        "Dmolar": 0.01,
        "Dmass": 0.01,
        "molar_mass": 0.001,
        "gas_constant": 0.001,
        "specific_gas_constant": 0.001,
        "compressibility_factor": 0.01,
        "Cpmolar": 0.01,
        "Cpmass": 0.01,
        "Cvmolar": 0.01,
        "Cvmass": 0.01,
        "gamma": 0.01,
        "C_gas_const": 0.01,
        "viscosity": 0.01,
        "conductivity": 0.01,
        "P_reducing": 0.01,
        "P_triple": 0.01,
        "T_reducing": 0.001,
        "T_triple": 0.001,
        "isothermal_compressibility": 0.01,
        "isobaric_expansion_coefficient": 0.01,
        "isentropic_expansion_coefficient": 0.01,
        "Prandtl": 0.01,
        "speed_sound": 0.01,
        "specific_heat_input": 0.01,
    }

    def assert_property_close(self, heprop, reference, name, tolerance):
        with self.subTest(property=name, backend=reference.backend):
            ratio = getattr(heprop, name) / getattr(reference, name)
            if isinstance(ratio, u.Quantity):
                ratio = ratio.to(u.dimensionless).magnitude
            self.assertAlmostEqual(ratio, 1.0, delta=tolerance)

    def assert_backend_matches(self, backend):
        empty = ctb.ThermState("helium", backend="HEPROP").copy()
        self.assertEqual(empty.backend, "HEPROP")
        self.assertEqual(empty.get_si("Dmass"), -inf)

        heprop = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)
        reference = ctb.ThermState("helium", backend=backend, P=1 * u.bar, T=300 * u.K)

        self.assertTrue(
            self.reference_offset_properties.isdisjoint(self.comparable_properties)
        )
        for name, tolerance in self.comparable_properties.items():
            self.assert_property_close(heprop, reference, name, tolerance)

        self.assertEqual(heprop.phase, reference.phase)
        self.assertEqual(heprop.name, reference.name)
        self.assertEqual(heprop.mole_fractions, [1.0])
        self.assertEqual(reference.mole_fractions[0], 1.0)
        self.assertEqual(heprop.mass_fractions, [1.0])
        self.assertAlmostEqual(reference.mass_fractions[0], 1.0)

        heprop_twophase = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, Q=0.4)
        reference_twophase = ctb.ThermState(
            "helium", backend=backend, P=1 * u.bar, Q=0.4
        )
        for name, tolerance in {
            "T": 0.01,
            "P": 0.001,
            "Q": 0.001,
            "Qmass": 0.001,
            "surface_tension": 0.02,
            "P_sat": 0.01,
            "T_sat": 0.01,
            "latent_heat": 0.01,
        }.items():
            self.assert_property_close(
                heprop_twophase, reference_twophase, name, tolerance
            )

        raw_si = ctb.ThermState("helium", backend="HEPROP")
        raw_si.update_si("P", 100_000.0, "T", 300.0)
        self.assertAlmostEqual(raw_si.get_si("P"), 100_000.0, delta=0.001)
        self.assertAlmostEqual(raw_si.get_si("T"), 300.0)
        self.assertAlmostEqual(raw_si.P, heprop.P)
        self.assertAlmostEqual(raw_si.T, heprop.T)
        self.assertAlmostEqual(raw_si.Dmass, heprop.Dmass)
        copied = heprop.copy()
        self.assertAlmostEqual(copied.P, heprop.P)
        self.assertAlmostEqual(copied.T, heprop.T)
        self.assertAlmostEqual(copied.Dmass, heprop.Dmass)
        twophase_copy = heprop_twophase.copy()
        for name in ("P", "Q", "Dmass"):
            self.assert_property_close(twophase_copy, heprop_twophase, name, 1e-6)

        # Validity limits describe backend capabilities and intentionally do
        # not have to equal the CoolProp/REFPROP model limits.
        self.assertLessEqual(heprop.T_min, heprop.T)
        self.assertGreaterEqual(heprop.T_max, heprop.T)
        self.assertGreaterEqual(heprop.P_max, heprop.P)

    def test_fluid_name(self):
        self.assertRaises(
            ValueError,
            ctb.ThermState,
            "nitrogen",
            T=300 * u.K,
            P=1 * u.bar,
            backend="HEPROP",
        )

    def test_all_parameters_match_heos(self):
        self.assert_backend_matches("HEOS")

    @unittest.skipIf(
        skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests."
    )
    def test_all_parameters_match_refprop(self):
        self.assert_backend_matches("REFPROP")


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
        """Test K calculation with Reynolds number (should warn)."""
        c = ctb.piping.Contraction(4 * u.inch, 2 * u.inch)

        # Should not raise exception but may warn
        K = c.K(Re=10000)
        self.assertIsInstance(K, float)
        self.assertGreater(K, 0)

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


class TestTubePattern(unittest.TestCase):
    @staticmethod
    def _matches(text: str) -> bool:
        """
        Return ``True`` if *text* matches ``TUBE_PATTERN`` exactly.
        Stripping whitespace makes the tests a little more forgiving.
        """
        return bool(ctb.piping.TUBE_PATTERN.fullmatch(text.strip()))

    # ---- Positive cases -------------------------------------------------
    def test_inches_with_quotes(self):
        self.assertTrue(self._matches('0.5"x0.25"'))
        self.assertTrue(self._matches('0.5" x 0.25"'))  # spaces around x

    def test_inches_spelled_out(self):
        self.assertTrue(self._matches("0.5 in x 0.35 in"))
        self.assertTrue(self._matches("0.5 inch x 0.35 inch"))

    def test_millimeters(self):
        self.assertTrue(self._matches("10mmx20mm"))
        self.assertTrue(self._matches("10 mm x 20 mm"))

    def test_centimeters(self):
        self.assertTrue(self._matches("5cm x 7cm"))
        self.assertTrue(self._matches("5 cm x 7 cm"))

    def test_micrometers(self):
        # both µm (Unicode mu) and plain "um"
        self.assertTrue(self._matches("100 um x 200 um"))

    def test_mixed_units(self):
        self.assertTrue(self._matches("0.5in x 12mm"))
        self.assertTrue(self._matches('2 cm x 0.75"'))

    # ---- Negative cases ------------------------------------------------
    def test_missing_second_dimension(self):
        self.assertFalse(self._matches('0.5"x'))  # incomplete second part
        self.assertFalse(self._matches("0.5in x"))  # incomplete second part
        self.assertFalse(self._matches('0.5"x0.25'))  # missing quote on second side

    def test_wrong_separator(self):
        self.assertFalse(self._matches("0.5in * 0.35in"))  # asterisk instead of x

    def test_extra_characters(self):
        self.assertFalse(self._matches('size: 0.5"x0.25"'))  # leading text
        self.assertFalse(self._matches('0.5"x0.25" end'))  # trailing text

    def test_invalid_units(self):
        self.assertFalse(self._matches("5ft x 7ft"))  # unsupported unit
        self.assertFalse(self._matches("10px x 20px"))  # unsupported unit


class TestNpsPattern(unittest.TestCase):
    """Unit tests for the NPS_PATTERN regular expression."""

    @staticmethod
    def _matches(text: str) -> bool:
        """Return True if text fully matches NPS_PATTERN."""
        return bool(ctb.piping.NPS_PATTERN.fullmatch(text.strip()))

    def test_basic_integer_forms(self):
        """Test basic integer NPS values with various spacing."""
        cases = [
            "nps 1 in sch10",
            "nps 1 in sch 10",
            "nps 1 inch sch 10",
            "nps 1in sch10",
            "nps 1in sch 10",
            "nps 1 sch10",
            "nps 1 sch 10",
            "1 in nps sch10",
            "1 in nps sch 10",
            "1in nps sch10",
            "1in nps sch 10",
            "1 nps sch10",
            "1 nps sch 10",
            "1 in sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertTrue(self._matches(s))

    def test_decimal_forms(self):
        """Test decimal NPS values with various spacing."""
        cases = [
            "nps 0.5 in sch10",
            "nps 1.5 in sch10",
            "nps 1.5 in sch 10",
            "nps 1.5in sch10",
            "nps 1.5in sch 10",
            "nps 1.5 sch10",
            "nps 1.5 sch 10",
            "1.5 in nps sch10",
            "1.5 in nps sch 10",
            "1.5in nps sch10",
            "1.5in nps sch 10",
            "1.5 nps sch10",
            "1.5 nps sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertTrue(self._matches(s))

    def test_rejects_zero_values(self):
        """Test that zero values are properly rejected."""
        cases = [
            "nps 0 in sch10",
            "nps 0 in sch 10",
            "nps 0in sch10",
            "nps 0in sch 10",
            "nps 0 sch10",
            "nps 0 sch 10",
            "0 in nps sch10",
            "0 in nps sch 10",
            "0in nps sch10",
            "0in nps sch 10",
            "0 nps sch10",
            "0 nps sch 10",
            "nps 0.0 sch 10",
            "nps 00.00 sch 10",
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertFalse(self._matches(s))

    def test_rejects_malformed_input(self):
        """Test that malformed or incomplete input is rejected."""
        cases = [
            "1 nps",  # Missing 'sch'
            "nps sch10",  # Missing size number
            "nps only",  # No valid numbers
            "random text",  # No match
            "sch NPS 1",  # Wrong order
            "1 in only",  # Missing 'nps' and 'sch'
            "",  # Empty string
            "sch 10",  # Missing NPS size
        ]
        for s in cases:
            with self.subTest(string=s):
                self.assertFalse(self._matches(s))


class TestLineContext(unittest.TestCase):
    def test_nps_parsing_basic(self):
        ctx = ctb.piping.LineContext.from_string("NPS 1 SCH10", length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 1.0)
        self.assertEqual(ctx.SCH, 10)
        self.assertEqual(ctx.length_unit, u.m)

    def test_nps_parsing_fractional(self):
        ctx = ctb.piping.LineContext.from_string('NPS 1/2" SCH10', length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 0.5)
        self.assertEqual(ctx.SCH, 10)
        self.assertEqual(ctx.length_unit, u.m)

    def test_nps_parsing_with_spaces_and_case(self):
        ctx = ctb.piping.LineContext.from_string("  nps 2.5 sch 40  ", length_unit="m")
        self.assertEqual(ctx.system, "NPS")
        self.assertAlmostEqual(ctx.D_nom, 2.5)
        self.assertEqual(ctx.SCH, 40)

    def test_tube_parsing_basic(self):
        ctx = ctb.piping.LineContext.from_string('0.5"x0.035"', length_unit="m")
        self.assertEqual(ctx.system, "tube")
        self.assertAlmostEqual(ctx.OD, 0.5 * u.inch)
        self.assertAlmostEqual(ctx.wall, 0.035 * u.inch)
        self.assertEqual(ctx.length_unit, u.m)

    def test_tube_parsing_with_spaces(self):
        ctx = ctb.piping.LineContext.from_string('  1.25" x 0.065"  ', length_unit="m")
        self.assertEqual(ctx.system, "tube")
        self.assertAlmostEqual(ctx.OD, 1.25 * u.inch)
        self.assertAlmostEqual(ctx.wall, 0.065 * u.inch)

    def test_custom_length_unit(self):
        ctx = ctb.piping.LineContext.from_string("NPS 1 SCH40", length_unit="ft")
        self.assertEqual(ctx.length_unit, u.ft)

    def test_invalid_context_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "DN25", length_unit="m"
            )  # not matching either pattern

    def test_invalid_tube_format_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "0.5x0.035", length_unit="m"
            )  # missing quote or x format

    def test_invalid_nps_format_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.LineContext.from_string(
                "NPS1SCH", length_unit="m"
            )  # malformed pattern

    def test_str_nps_complete(self):
        ctx = ctb.piping.LineContext(
            system="NPS", dimensions={"D_nom": 1.0, "SCH": 40}, length_unit=u.m
        )
        s = str(ctx)
        self.assertIn("NPS 1 SCH 40", s)
        self.assertIn("[m]", s)

    def test_str_nps_incomplete(self):
        ctx = ctb.piping.LineContext(
            system="NPS",
            dimensions={"D_nom": 2.0},  # missing SCH
            length_unit=u.ft,
        )
        s = str(ctx)
        self.assertIn("incomplete", s)
        self.assertIn("[ft]", s)

    def test_str_tube_complete(self):
        ctx = ctb.piping.LineContext(
            system="tube",
            dimensions={"OD": Q_("0.5 inch"), "wall": Q_("0.035 inch")},
            length_unit=u.m,
        )
        s = str(ctx)
        self.assertIn("0.5 in", s)
        self.assertIn("0.035 in", s)
        self.assertIn("tube", s)
        self.assertIn("[m]", s)

    def test_str_tube_incomplete(self):
        ctx = ctb.piping.LineContext(
            system="tube",
            dimensions={"OD": Q_("0.5 in")},  # missing wall
            length_unit=u.m,
        )
        s = str(ctx)
        self.assertIn("incomplete", s)
        self.assertIn("[m]", s)

    def test_str_custom_system(self):
        ctx = ctb.piping.LineContext(
            system="custom", dimensions={"D": 0.01}, length_unit=u.cm
        )
        s = str(ctx)
        self.assertIn("custom line", s)
        self.assertIn("D=0.01", s)
        self.assertIn("[cm]", s)

    def test_str_handles_non_pint_length_unit(self):
        ctx = ctb.piping.LineContext(
            system="NPS",
            dimensions={"D_nom": 1.0, "SCH": 10},
            length_unit="m",  # string instead of Pint unit
        )
        s = str(ctx)
        self.assertIn("[m]", s)
        self.assertIn("NPS 1 SCH 10", s)


class TestCreateElement(unittest.TestCase):
    def setUp(self):
        self.ctx_tube = ctb.piping.LineContext.from_string(
            '0.5"x0.035"', length_unit="m"
        )
        self.ctx_pipe = ctb.piping.LineContext.from_string(
            "NPS 1 SCH10", length_unit="m"
        )

    def test_numeric_description_creates_tube_or_pipe(self):
        el1 = ctb.piping.create_element(2.0, self.ctx_tube)
        self.assertIsInstance(el1, ctb.piping.Tube)
        self.assertEqual(el1.OD, 0.5 * u.inch)
        self.assertEqual(el1.wall, 0.035 * u.inch)
        self.assertEqual(el1.L, 2.0 * u.m)

        el2 = ctb.piping.create_element(3.0, self.ctx_pipe)
        self.assertIsInstance(el2, ctb.piping.Pipe)
        self.assertEqual(el2.D, 1.0)
        self.assertEqual(el2.SCH, 10)
        self.assertEqual(el2.L, 3.0 * u.m)

    def test_elbow_creation(self):
        el1 = ctb.piping.create_element("elbow", self.ctx_tube)
        self.assertIsInstance(el1, ctb.piping.Elbow)
        self.assertEqual(el1.OD, 0.5 * u.inch)
        self.assertEqual(el1.wall, 0.035 * u.inch)

        el2 = ctb.piping.create_element("elbow", self.ctx_pipe)
        self.assertIsInstance(el2, ctb.piping.PipeElbow)
        self.assertEqual(el2.D, 1.0)
        self.assertEqual(el2.SCH, 10)

    def test_tee_creation_run_and_branch(self):
        el_run = ctb.piping.create_element("teer", self.ctx_tube)
        self.assertIsInstance(el_run, ctb.piping.Tee)
        self.assertEqual(el_run.direction, "run")

        el_branch = ctb.piping.create_element("teeb", self.ctx_tube)
        self.assertEqual(el_branch.direction, "branch")

        el_run = ctb.piping.create_element("teer", self.ctx_pipe)
        self.assertIsInstance(el_run, ctb.piping.PipeTee)
        self.assertEqual(el_run.direction, "run")

        el_branch = ctb.piping.create_element("teeb", self.ctx_pipe)
        self.assertEqual(el_branch.direction, "branch")

    def test_valve_creation(self):
        el = ctb.piping.create_element("cv=2.5", self.ctx_tube)
        self.assertIsInstance(el, ctb.piping.Valve)
        self.assertEqual(el.Cv, 2.5)
        self.assertEqual(el.D, 0.5 * u.inch)

    def test_invalid_tee_suffix_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.create_element("teex", self.ctx_tube)

    def test_unrecognized_description_raises(self):
        with self.assertRaises(ValueError):
            ctb.piping.create_element("foobar", self.ctx_tube)


if __name__ == "__main__":
    unittest.main()
