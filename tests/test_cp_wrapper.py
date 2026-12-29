"""ThermState: properties, inputs, copies and native CoolProp calls."""

import copy
import unittest
import warnings
from math import inf, isnan

import CoolProp.CoolProp as CP
import pint

import CryoToolBox as ctb
from CryoToolBox.cp_wrapper import (
    BranchSelectionNotImplementedError,
    CP_const_unit,
    CryoToolBoxFutureWarning,
    _HAS_QMASS,
)
from tests.common import ht, known_defect, setUpModule, u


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


class CloseTestCase(unittest.TestCase):
    """Relative comparison that checks units and works for negative values."""

    def assertClose(self, expected, calculated, tolerance=1e-6, msg=None):
        error = abs((calculated - expected) / expected)
        if isinstance(error, u.Quantity):
            error = error.m_as(u.dimensionless)
        note = f"expected {expected}, calculated {calculated}"
        self.assertLess(error, tolerance, f"{msg}: {note}" if msg else note)


class CpWrapperTest(CloseTestCase):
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
        self.assertClose(L, liquid.latent_heat)
        self.assertLess(abs(vapor.latent_heat / L), 1e-6)
        self.assertClose(0.5 * L, two_phase.latent_heat)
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
        self.assertClose(q_molar.T, q_mass.T)
        self.assertClose(q_molar.Hmass, q_mass.Hmass)

    def test_update_with_guesses_stub(self):
        fluid = ctb.ThermState("water")
        with self.assertRaises(BranchSelectionNotImplementedError):
            fluid.update_with_guesses("Hmass", 1, "Q", 1, T_guess=470 * u.K)

    def test_get_si_and_update_si_use_coolprop_units(self):
        fluid = ctb.ThermState("nitrogen", P=500 * u.kPa, T=300 * u.K)
        fluid_si = ctb.ThermState("nitrogen")
        fluid_si.update_si("P", 500_000.0, "T", 300.0)
        self.assertClose(500_000.0, fluid.get_si("P"))
        self.assertClose(300.0, fluid.get_si("T"))
        self.assertClose(fluid.get_si("Dmass"), fluid_si.get_si("Dmass"))
        self.assertClose(fluid.get_si("Hmass"), fluid_si.get_si("Hmass"))

        fluid_ph = ctb.ThermState("nitrogen")
        fluid_ph.update_si("P", fluid.get_si("P"), "Hmass", fluid.get_si("Hmass"))
        self.assertClose(fluid.get_si("T"), fluid_ph.get_si("T"))

    def test_native_wrappers_match_legacy_calculations(self):
        fluid = ctb.ThermState("nitrogen", P=200 * u.kPa, T=90 * u.K)
        self.assertClose(
            _legacy_compressibility_factor(fluid), fluid.compressibility_factor
        )
        self.assertLess(abs((_legacy_P_sat(fluid) - fluid.P_sat) / fluid.P_sat), 1e-5)
        self.assertLess(abs((_legacy_T_sat(fluid) - fluid.T_sat) / fluid.T_sat), 1e-5)

        two_phase = ctb.ThermState("nitrogen", P=200 * u.kPa, Q=0.25)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", CryoToolBoxFutureWarning)
            self.assertClose(_legacy_latent_heat(two_phase), two_phase.latent_heat)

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


class CPWrapperTest(CloseTestCase):
    """Test for additional methods of ThermState class"""

    def test_copy(self):
        """Minimal test of copy method"""
        test_state = ht.ThermState("nitrogen")
        test_state.update_kw(T=300 * u.K, P=1 * u.MPa)
        test_state_copy = test_state.copy()
        self.assertClose(test_state.T, test_state_copy.T)
        self.assertClose(test_state.P, test_state_copy.P)
        self.assertClose(test_state.Dmass, test_state_copy.Dmass)

        twophase = ht.ThermState("nitrogen", P=2 * u.bar, Q=0.4)
        twophase_copy = twophase.copy()
        self.assertClose(twophase.P, twophase_copy.P)
        self.assertClose(twophase.Q, twophase_copy.Q)
        self.assertClose(twophase.Hmass, twophase_copy.Hmass)

        legacy_copy = _legacy_copy(test_state)
        # The legacy T/Smass inverse flash is a solver result that varies
        # between CoolProp builds.
        for property_name in ("T", "P"):
            expected = getattr(test_state, property_name)
            calculated = getattr(legacy_copy, property_name)
            self.assertClose(expected, calculated, msg=property_name)

    def test_standard(self):
        for conditions, pressure, temperature in (
            ("NTP", ht.P_NTP, ht.T_NTP),
            ("MSC", ht.P_MSC, ht.T_MSC),
            ("STD", ht.P_STD, ht.T_STD),
        ):
            standard = ht.AIR.to_standard(conditions=conditions)
            self.assertClose(pressure, standard.P)
            self.assertClose(temperature, standard.T)

    def test_str(self):
        """The words and rounded numbers; spacing of the units is up to Pint."""
        argon = ctb.ThermState("argon", P=ctb.P_NTP, T=ctb.T_NTP)
        self.assertRegex(str(argon), r"^argon at T: 293\s*K and P: 1\.01\s*bar$")
        argon.update_kw(P=argon.P, Q=0)
        self.assertRegex(str(argon), r"^saturated argon liquid at P: 1\.01\s*bar$")
        argon.update_kw(P=argon.P, Q=1)
        self.assertRegex(str(argon), r"^saturated argon vapor at P: 1\.01\s*bar$")
        argon.update_kw(P=argon.P, Q=0.5)
        self.assertRegex(str(argon), r"^argon at P: 1\.01\s*bar and Q: 0\.50$")


class PropertyTest(CloseTestCase):
    """Properties against CoolProp's PropsSI, published values and formulas."""

    # ThermState name: (PropsSI name, SI unit)
    PROPERTIES = {
        "T": ("T", u.K),
        "P": ("P", u.Pa),
        "Dmass": ("Dmass", u.kg / u.m**3),
        "Dmolar": ("Dmolar", u.mol / u.m**3),
        "Hmass": ("Hmass", u.J / u.kg),
        "Hmolar": ("Hmolar", u.J / u.mol),
        "Smass": ("Smass", u.J / u.kg / u.K),
        "Smolar": ("Smolar", u.J / u.mol / u.K),
        "Cpmass": ("Cpmass", u.J / u.kg / u.K),
        "Cpmolar": ("Cpmolar", u.J / u.mol / u.K),
        "Cvmass": ("Cvmass", u.J / u.kg / u.K),
        "Cvmolar": ("Cvmolar", u.J / u.mol / u.K),
        "viscosity": ("viscosity", u.Pa * u.s),
        "conductivity": ("conductivity", u.W / u.m / u.K),
        "speed_sound": ("speed_of_sound", u.m / u.s),
        "isothermal_compressibility": ("isothermal_compressibility", 1 / u.Pa),
        "isobaric_expansion_coefficient": ("isobaric_expansion_coefficient", 1 / u.K),
        "isentropic_expansion_coefficient": (
            "isentropic_expansion_coefficient",
            u.dimensionless,
        ),
        "Prandtl": ("Prandtl", None),
        "compressibility_factor": ("Z", None),
        "Z": ("Z", None),
        "molar_mass": ("molar_mass", u.kg / u.mol),
        "gas_constant": ("gas_constant", u.J / u.mol / u.K),
        "T_critical": ("Tcrit", u.K),
        "P_critical": ("pcrit", u.Pa),
        "Dmolar_critical": ("rhomolar_critical", u.mol / u.m**3),
        "Dmass_critical": ("rhomass_critical", u.kg / u.m**3),
        "T_reducing": ("T_reducing", u.K),
        "P_reducing": ("p_reducing", u.Pa),
        "T_triple": ("Ttriple", u.K),
        "P_triple": ("p_triple", u.Pa),
        "T_max": ("Tmax", u.K),
        "T_min": ("Tmin", u.K),
        "P_max": ("pmax", u.Pa),
    }

    def assert_matches_coolprop(self, T, P):
        state = ctb.ThermState("nitrogen", P=P * u.Pa, T=T * u.K)
        for name, (coolprop_name, unit) in self.PROPERTIES.items():
            with self.subTest(property=name):
                expected = CP.PropsSI(coolprop_name, "T", T, "P", P, "nitrogen")
                calculated = getattr(state, name)
                if unit is not None:
                    calculated = calculated.m_as(unit)
                self.assertClose(expected, calculated)
                if name in CP_const_unit:
                    self.assertClose(expected, state.get_si(name))

    def test_gas_properties(self):
        """Nitrogen gas, 300 K and 5 bar."""
        self.assert_matches_coolprop(300.0, 5e5)

    def test_liquid_properties(self):
        """Nitrogen liquid, 80 K and 5 bar."""
        self.assert_matches_coolprop(80.0, 5e5)

    def test_two_phase_properties(self):
        state = ctb.ThermState("nitrogen", P=1 * u.bar, Q=0.3)
        self.assertClose(0.3, state.Q)
        self.assertClose(0.3, state.Qmass)
        expected = CP.PropsSI("surface_tension", "P", 1e5, "Q", 0.3, "nitrogen")
        self.assertClose(expected, state.surface_tension.m_as(u.N / u.m))

    def test_transport_check_values(self):
        """Lemmon and Jacobsen, Int. J. Thermophys. 25 (2004), check values.

        Not nitrogen: CoolProp 8.1 replaced its transport models.
        """
        for fluid, D, viscosity, conductivity in (
            ("argon", 33, 184.232, 111.266),
            ("oxygen", 35, 172.136, 146.044),
        ):
            state = ctb.ThermState(fluid, T=100 * u.K, Dmolar=D * u.mol / u.L)
            self.assertClose(viscosity * u.uPa * u.s, state.viscosity, 1e-4)
            self.assertClose(conductivity * u.mW / u.m / u.K, state.conductivity, 1e-4)

    def test_boiling_water(self):
        """Water at 1 atm, NIST/IAPWS: 99.974 degC, 2256.5 kJ/kg, 58.9 mN/m."""
        water = ctb.ThermState("water", P=1 * u.atm, Q=0)
        self.assertClose((99.974 + 273.15) * u.K, water.T, 1e-4)
        self.assertClose(2256.5 * u.kJ / u.kg, water.latent_heat, 1e-3)
        self.assertClose(58.9 * u.mN / u.m, water.surface_tension, 2e-3)

    def test_ideal_gas_limit(self):
        """Helium at 1 kPa is a monatomic ideal gas: cp = 5/2 R, gamma = 5/3."""
        T, P = 300 * u.K, 1 * u.kPa
        R = 8.314462618 * u.J / u.mol / u.K
        M = 4.002602 * u.g / u.mol
        helium = ctb.ThermState("helium", T=T, P=P)
        for name, expected in {
            "compressibility_factor": 1,
            "Dmass": P * M / (R * T),
            "Cpmolar": 5 / 2 * R,
            "Cvmolar": 3 / 2 * R,
            "gamma": 5 / 3,
            "speed_sound": (5 / 3 * R * T / M) ** 0.5,
            "specific_gas_constant": R / M,
            "isothermal_compressibility": 1 / P,
            "isobaric_expansion_coefficient": 1 / T,
            "isentropic_expansion_coefficient": 5 / 3,
            # v*(dh/dv)_p = cp*T because v is proportional to T
            "specific_heat_input": 5 / 2 * R / M * T,
        }.items():
            with self.subTest(property=name):
                self.assertClose(expected, getattr(helium, name), 1e-4)

    def test_specific_heat_input_of_liquid(self):
        """v*(dh/dv)_p = cp/beta, beta being the thermal expansion coefficient."""
        liquid = ctb.ThermState("nitrogen", P=5 * u.bar, T=80 * u.K)
        expected = liquid.Cpmass / liquid.isobaric_expansion_coefficient
        self.assertClose(expected, liquid.specific_heat_input)

    def test_first_partial_deriv(self):
        """(dh/dT)_p is cp, and (dp/dD)_T is 1/(D*isothermal compressibility)."""
        liquid = ctb.ThermState("nitrogen", P=5 * u.bar, T=80 * u.K)
        self.assertClose(liquid.Cpmass, liquid.first_partial_deriv("Hmass", "T", "P"))
        self.assertClose(
            1 / (liquid.Dmass * liquid.isothermal_compressibility),
            liquid.first_partial_deriv("P", "Dmass", "T"),
        )

    def test_M_and_MZT(self):
        """Argon close to ideal gas: M = 39.948, MZT = sqrt(M/(Z*T))."""
        argon = ctb.ThermState("argon", P=1 * u.kPa, T=300 * u.K)
        self.assertClose(39.948, argon.M, 1e-5)
        self.assertClose((39.948 / (300 * u.K)) ** 0.5, argon.MZT, 1e-4)
        # Dense gas, Z = 0.71
        argon.update_kw(P=100 * u.bar, T=200 * u.K)
        Z = CP.PropsSI("Z", "P", 100e5, "T", 200, "argon")
        self.assertClose((39.948 / (Z * 200 * u.K)) ** 0.5, argon.MZT, 1e-4)

    def test_C_gas_const(self):
        """ASME VIII-1 fig. 11-1: C = 356 for k = 1.4, 377 for k = 1.66.

        The same formula in metric units is 3600*sqrt(k*(...)/8314.46).
        """
        air = ctb.ThermState("air", P=5 * u.bar, T=300 * u.K)
        us_unit = u.lb / (u.hr * u.lbf) * u.degR**0.5
        self.assertClose(356 * us_unit, air.C_us, 2e-3)
        self.assertClose(356 * us_unit, air.C_gas_const, 2e-3)
        self.assertClose(356 * us_unit, air.C, 2e-3)
        helium = ctb.ThermState("helium", P=5 * u.bar, T=300 * u.K)
        self.assertClose(377 * us_unit, helium.C_us, 3e-3)
        k = 1.4
        root = (k * (2 / (k + 1)) ** ((k + 1) / (k - 1))) ** 0.5
        si_unit = u.s**2 / (u.hr * u.m) * u.K**0.5
        self.assertClose(3600 * root / 8314.46**0.5 * si_unit, air.C_si, 2e-3)
        # C_us and C_si promise their units, so users may take the plain number.
        self.assertClose(356, air.C_us.magnitude, 2e-3)
        self.assertClose(3600 * root / 8314.46**0.5, air.C_si.magnitude, 2e-3)

    @known_defect("THM-15")
    def test_C_gas_const_does_not_warn(self):
        """The gamma transition warning is for user code, not for the package."""
        air = ctb.ThermState("air", P=5 * u.bar, T=300 * u.K)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", CryoToolBoxFutureWarning)
            _ = air.C_gas_const
        self.assertEqual([], [str(item.message) for item in caught])

    def test_internal_energy(self):
        """u = h - p/D."""
        gas = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        expected = (gas.Hmass - gas.P / gas.Dmass).m_as(u.J / u.kg)
        self.assertClose(expected, gas.get_si("Umass"))

    def test_minimum_pressure(self):
        """Nitrogen triple point, 12.52 kPa (Span et al., 2000)."""
        nitrogen = ctb.ThermState("nitrogen")
        self.assertClose(12.52e3, nitrogen.get_si("P_min"), 1e-3)

    @known_defect("THM-17")
    def test_internal_energy_property(self):
        """u = h - p/D."""
        gas = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        self.assertClose(gas.Hmass - gas.P / gas.Dmass, gas.Umass)

    def test_phase_regions(self):
        """Nitrogen: critical point 126.19 K and 33.96 bar."""
        for T, P, phase, super_critical, text in (
            (80, 5, 0, False, "Subcritical liquid"),
            (300, 50, 1, True, "p > pc, T > Tc"),
            (100, 50, 3, True, "p > pc, T < Tc"),
            (100, 1, 5, False, "Subcritical gas"),
        ):
            state = ctb.ThermState("nitrogen", T=T * u.K, P=P * u.bar)
            with self.subTest(T=T, P=P):
                self.assertEqual(phase, int(state.phase))
                self.assertEqual(super_critical, state.is_super_critical)
                self.assertIn(text, state.phase_str)

    def test_latent_heat_needs_two_phases(self):
        gas = ctb.ThermState("nitrogen", P=5 * u.bar, T=300 * u.K)
        with self.assertRaises(ValueError):
            _ = gas.latent_heat


class InputTest(CloseTestCase):
    """Ways to set the state."""

    def test_input_pairs_in_any_order(self):
        """Every pair must lead back to the T and P that gave its values."""
        units = {
            "T": u.K,
            "P": u.Pa,
            "Dmass": u.kg / u.m**3,
            "Dmolar": u.mol / u.m**3,
            "Hmass": u.J / u.kg,
            "Hmolar": u.J / u.mol,
            "Smass": u.J / u.kg / u.K,
            "Smolar": u.J / u.mol / u.K,
            "Umass": u.J / u.kg,
            "Umolar": u.J / u.mol,
        }
        pairs = (
            ("P", "T"),
            ("Dmass", "T"),
            ("Dmolar", "T"),
            ("Dmass", "P"),
            ("Dmolar", "P"),
            ("Hmass", "P"),
            ("Hmolar", "P"),
            ("Smass", "P"),
            ("Smolar", "P"),
            ("Umass", "P"),
            ("Umolar", "P"),
            ("Hmass", "Smass"),
        )
        for T, P in ((300.0, 5e5), (80.0, 5e5)):
            values = {
                name: CP.PropsSI(name, "T", T, "P", P, "nitrogen") * unit
                for name, unit in units.items()
            }
            for first, second in pairs + tuple(pair[::-1] for pair in pairs):
                with self.subTest(T=T, pair=(first, second)):
                    state = ctb.ThermState(
                        "nitrogen", **{first: values[first], second: values[second]}
                    )
                    self.assertClose(T * u.K, state.T, 1e-5)
                    # Liquid pressure is very sensitive to density.
                    self.assertClose(P * u.Pa, state.P, 1e-3)

    def test_quality_pairs_in_any_order(self):
        """Nitrogen boils at 77.355 K and 1 atm (Span et al., 2000)."""
        T, P = 77.355 * u.K, 1 * u.atm
        for inputs in ({"P": P, "Q": 0.3}, {"Q": 0.3, "P": P}):
            state = ctb.ThermState("nitrogen", **inputs)
            self.assertClose(T, state.T, 1e-4)
            self.assertClose(0.3, state.Q)
        for inputs in ({"T": T, "Q": 0.3}, {"Q": 0.3, "T": T}):
            state = ctb.ThermState("nitrogen", **inputs)
            self.assertClose(P, state.P, 1e-3)
            self.assertClose(0.3, state.Q)

    def test_input_units_are_converted(self):
        """100 psi is 689475.7 Pa and 80.33 degF is 300 K."""
        state = ctb.ThermState("nitrogen", P=100 * u.psi, T=ctb.Q_(80.33, u.degF))
        self.assertClose(689475.7 * u.Pa, state.P)
        self.assertClose(300 * u.K, state.T)

    def test_wrong_inputs(self):
        state = ctb.ThermState("nitrogen")
        with self.assertRaises(TypeError):
            state.update_kw(P=1 * u.bar)
        with self.assertRaises(TypeError):
            state.update_kw(P=1 * u.bar, T=300 * u.K, Q=1)
        with self.assertRaises(pint.DimensionalityError):
            state.update_kw(P=300 * u.K, T=1 * u.bar)
        with self.assertRaises((KeyError, ValueError)):
            state.update_kw(P=1 * u.bar, pressure=1 * u.bar)
        with self.assertRaises(ValueError):
            state.update_si("P", 1e5, "pressure", 1e5)
        with self.assertRaises(ValueError):
            state.update_si("P_sat", 1e5, "T", 77)
        with self.assertRaises(ValueError):
            state.get_si("pressure")

    def test_coolprop_accepts_entropy_and_quality(self):
        """Precondition for the test below: CoolProp itself has this input pair."""
        entropy = CP.PropsSI("Smass", "P", 2e5, "Q", 1, "nitrogen")
        state = CP.AbstractState("HEOS", "nitrogen")
        state.update(CP.QSmass_INPUTS, 1, entropy)
        self.assertClose(2e5, state.p(), 1e-4)

    @known_defect("THM-6")
    def test_entropy_and_quality(self):
        """Entropy of saturated vapor at 2 bar must lead back to 2 bar."""
        entropy = CP.PropsSI("Smass", "P", 2e5, "Q", 1, "nitrogen")
        state = ctb.ThermState("nitrogen", Smass=entropy * u.J / u.kg / u.K, Q=1)
        self.assertClose(2 * u.bar, state.P, 1e-4)


def n2_o2_mixture(backend="HEOS", **state_parameters):
    """Return 0.79 mol nitrogen and 0.21 mol oxygen."""
    mixture = ctb.ThermState("nitrogen&oxygen", backend=backend)
    mixture.set_mole_fractions(0.79, 0.21)
    if state_parameters:
        mixture.update_kw(**state_parameters)
    return mixture


class MixtureTest(CloseTestCase):
    """Nitrogen (28.0134 g/mol) and oxygen (31.9988 g/mol) with HEOS."""

    M_N2, M_O2 = 28.0134, 31.9988
    M_MIX = 0.79 * 28.0134 + 0.21 * 31.9988

    def test_set_mole_fractions(self):
        mixture = n2_o2_mixture()
        self.assertClose(self.M_MIX, mixture.M, 1e-5)
        self.assertClose(0.79, mixture.mole_fractions[0])
        self.assertClose(0.21, mixture.mole_fractions[1])
        self.assertClose(0.79 * self.M_N2 / self.M_MIX, mixture.mass_fractions[0], 1e-5)
        self.assertClose(0.21 * self.M_O2 / self.M_MIX, mixture.mass_fractions[1], 1e-5)

    def test_set_mass_fractions(self):
        mixture = ctb.ThermState("nitrogen&oxygen")
        mixture.set_mass_fractions(0.6, 0.4)
        moles_N2, moles_O2 = 0.6 / self.M_N2, 0.4 / self.M_O2
        total = moles_N2 + moles_O2
        self.assertClose(moles_N2 / total, mixture.mole_fractions[0], 1e-5)
        self.assertClose(moles_O2 / total, mixture.mole_fractions[1], 1e-5)
        self.assertClose(1 / total, mixture.M, 1e-5)

    def test_set_volu_fractions(self):
        """Only the incompressible brines use volume fractions."""
        glycol = ctb.ThermState("AEG", backend="INCOMP")
        glycol.set_volu_fractions(0.5)
        glycol.update_kw(P=1 * u.bar, T=293.15 * u.K)
        expected = CP.PropsSI("Dmass", "T", 293.15, "P", 1e5, "INCOMP::AEG[0.5]")
        self.assertClose(expected * u.kg / u.m**3, glycol.Dmass)

    def test_density_is_that_of_the_mixture(self):
        """Ideal gas: D = P*M/(R*T); Z is 0.9998 at this state."""
        mixture = n2_o2_mixture(P=1 * u.bar, T=300 * u.K)
        expected = 1e5 * self.M_MIX * 1e-3 / (8.314462618 * 300)
        self.assertClose(expected * u.kg / u.m**3, mixture.Dmass, 1e-3)

    def test_Qmass_of_mixture(self):
        """Mass balance: Qmass = Q*M(vapor)/M(mixture)."""
        mixture = n2_o2_mixture(P=1 * u.bar, Q=0.5)
        raw = CP.AbstractState("HEOS", "nitrogen&oxygen")
        raw.set_mole_fractions([0.79, 0.21])
        raw.update(CP.PQ_INPUTS, 1e5, 0.5)
        y_N2, y_O2 = raw.mole_fractions_vapor()
        M_vapor = y_N2 * self.M_N2 + y_O2 * self.M_O2
        self.assertClose(0.5, mixture.Q)
        self.assertClose(0.5 * M_vapor / self.M_MIX, mixture.Qmass, 1e-5)

    @known_defect("THM-1")
    def test_copy_keeps_composition(self):
        mixture = n2_o2_mixture(P=1 * u.bar, T=300 * u.K)
        copied = mixture.copy()
        self.assertClose(0.79, copied.mole_fractions[0])
        self.assertClose(mixture.Dmass, copied.Dmass)

    @known_defect("THM-1")
    def test_to_standard_keeps_composition(self):
        """Ideal gas density at 20 degC and 1 atm."""
        standard = n2_o2_mixture(P=5 * u.bar, T=250 * u.K).to_standard("NTP")
        expected = 101325 * self.M_MIX * 1e-3 / (8.314462618 * 293.15)
        self.assertClose(expected * u.kg / u.m**3, standard.Dmass, 1e-3)


class CopyTest(CloseTestCase):
    """copy() and to_standard() of pure fluids."""

    CASE_SENSITIVE_NAMES = ("R134a", "CO", "SF6")

    def test_copy_saturated_states(self):
        for quality in (0, 1):
            state = ctb.ThermState("helium", P=1 * u.bar, Q=quality)
            copied = state.copy()
            self.assertAlmostEqual(quality, copied.Q)
            self.assertClose(state.T, copied.T)
            self.assertClose(state.Dmass, copied.Dmass)

    def test_copy_is_independent(self):
        state = ctb.ThermState("nitrogen", P=1 * u.bar, T=300 * u.K)
        copied = state.copy()
        copied.update_kw(P=5 * u.bar, T=200 * u.K)
        self.assertClose(1 * u.bar, state.P)
        self.assertClose(300 * u.K, state.T)

    def test_copy_before_first_update(self):
        copied = ctb.ThermState("nitrogen").copy()
        self.assertEqual("nitrogen", copied.name)
        copied.update_kw(P=1 * u.atm, Q=0)
        self.assertClose(77.355 * u.K, copied.T, 1e-4)

    def test_to_standard_density(self):
        """Conditions written out: 68 degF, 15 degC and 60 degF."""
        state = ctb.ThermState("helium", P=1 * u.bar, Q=0)
        for conditions, T, P in (
            ("NTP", 293.15, 101325),
            ("MSC", 288.15, 101325),
            ("STD", 288.706, 101353),
        ):
            with self.subTest(conditions=conditions):
                expected = CP.PropsSI("Dmass", "T", T, "P", P, "helium")
                standard = state.to_standard(conditions=conditions)
                self.assertClose(expected * u.kg / u.m**3, standard.Dmass, 1e-5)
        self.assertClose(1 * u.bar, state.P)
        self.assertAlmostEqual(0, state.Q)

    def test_to_standard_unknown_conditions(self):
        state = ctb.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        with self.assertRaises(ValueError):
            state.to_standard(conditions="STP")

    def test_case_sensitive_names_load(self):
        """Precondition for the test below. Gas density is above the ideal one."""
        for name in self.CASE_SENSITIVE_NAMES:
            state = ctb.ThermState(name, P=1 * u.bar, T=300 * u.K)
            ideal = (1 * u.bar) * state.molar_mass / (state.gas_constant * state.T)
            self.assertClose(ideal, state.Dmass, 0.03, msg=name)

    @known_defect("THM-3")
    def test_copy_case_sensitive_names(self):
        for name in self.CASE_SENSITIVE_NAMES:
            state = ctb.ThermState(name, P=1 * u.bar, T=300 * u.K)
            self.assertClose(state.Dmass, state.copy().Dmass, msg=name)

    def test_two_phase_air_set_by_density(self):
        """Precondition for the test below: the density lies between the phases."""
        state = ctb.ThermState("air", Dmass=300 * u.kg / u.m**3, T=100 * u.K)
        self.assertClose(300 * u.kg / u.m**3, state.Dmass)
        self.assertTrue(0 < state.Q < 1)

    @known_defect("THM-19")
    def test_copy_two_phase_air_set_by_density(self):
        state = ctb.ThermState("air", Dmass=300 * u.kg / u.m**3, T=100 * u.K)
        copied = state.copy()
        self.assertClose(state.Dmass, copied.Dmass, 1e-4)
        self.assertClose(state.T, copied.T, 1e-4)

    @known_defect("THM-14")
    def test_copy_module_gives_independent_state(self):
        state = ctb.ThermState("nitrogen", P=1 * u.bar, T=300 * u.K)
        copy.copy(state).update_kw(P=5 * u.bar, T=300 * u.K)
        self.assertClose(1 * u.bar, state.P)

    @known_defect("THM-14")
    def test_deepcopy(self):
        state = ctb.ThermState("nitrogen", P=1 * u.bar, T=300 * u.K)
        self.assertClose(state.Dmass, copy.deepcopy(state).Dmass)


class SaturationTest(CloseTestCase):
    """T_sat and P_sat of pure fluids."""

    def assert_not_a_number(self, state, name):
        """Accept an exception or nan: which one is right is not decided."""
        try:
            value = getattr(state, name).magnitude
        except (AttributeError, NameError, TypeError):
            raise  # A programming error is not an answer
        except Exception:
            return
        self.assertTrue(isnan(value), f"{state} returned {name} = {value}")

    def test_normal_boiling_points(self):
        """NIST Chemistry WebBook, boiling points at 1 atm."""
        for fluid, T_boil in (
            ("helium", 4.222),
            ("hydrogen", 20.369),
            ("nitrogen", 77.355),
            ("argon", 87.302),
            ("oxygen", 90.188),
        ):
            with self.subTest(fluid=fluid):
                gas = ctb.ThermState(fluid, P=1 * u.atm, T=300 * u.K)
                self.assertClose(T_boil * u.K, gas.T_sat, 1e-3)
                liquid = ctb.ThermState(fluid, P=2 * u.atm, T=T_boil * u.K)
                # The last digit of the helium temperature is 0.1 % in pressure.
                self.assertClose(1 * u.atm, liquid.P_sat, 3e-3)

    def test_direct_flash(self):
        """CoolProp saturation calculation, within 1 %."""
        for fluid, T in (
            ("helium", 3.0),
            ("helium", 5.0),
            ("neon", 27.0),
            ("nitrogen", 70.0),
            ("nitrogen", 120.0),
            ("water", 300.0),
        ):
            with self.subTest(fluid=fluid, T=T):
                P = CP.PropsSI("P", "T", T, "Q", 0, fluid)
                state = ctb.ThermState(fluid, T=T * u.K, P=1.05 * P * u.Pa)
                self.assertClose(P * u.Pa, state.P_sat, 0.01)
                self.assertClose(P, state.get_si("P_sat"), 0.01)
                state.update_kw(P=P * u.Pa, T=1.05 * T * u.K)
                self.assertClose(T * u.K, state.T_sat, 0.01)
                self.assertClose(T, state.get_si("T_sat"), 0.01)

    @known_defect("THM-13")
    def test_helium_P_sat_is_not_approximate(self):
        """At 4.2 K the approximate equation is 0.16 % high."""
        expected = CP.PropsSI("P", "T", 4.2, "Q", 0, "helium")
        state = ctb.ThermState("helium", T=4.2 * u.K, P=2 * u.bar)
        self.assertClose(expected * u.Pa, state.P_sat, 1e-4)

    def test_P_sat_above_critical_temperature(self):
        for fluid, T in (("helium", 10), ("nitrogen", 200)):
            state = ctb.ThermState(fluid, T=T * u.K, P=1 * u.bar)
            self.assertGreater(state.T, state.T_critical)
            self.assert_not_a_number(state, "P_sat")

    def test_states_above_critical_pressure(self):
        """Precondition for the tests below. Helium: 2.275 to 2.283 bar."""
        for P in (2.5, 10):
            state = ctb.ThermState("helium", P=P * u.bar, T=10 * u.K)
            self.assertGreater(state.P, state.P_critical)
            self.assertClose(2.28 * u.bar, state.P_critical, 0.01)

    @known_defect("THM-2")
    def test_T_sat_just_above_critical_pressure(self):
        """Helium at 2.5 bar has no boiling point; 3.5 K looks believable."""
        state = ctb.ThermState("helium", P=2.5 * u.bar, T=10 * u.K)
        self.assert_not_a_number(state, "T_sat")

    @known_defect("THM-2")
    def test_T_sat_far_above_critical_pressure(self):
        state = ctb.ThermState("helium", P=10 * u.bar, T=10 * u.K)
        self.assert_not_a_number(state, "T_sat")
