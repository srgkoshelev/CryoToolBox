"""ThermState: properties, inputs, copies and native CoolProp calls."""

import unittest
import warnings
from math import inf

import CryoToolBox as ctb
from CryoToolBox.cp_wrapper import (
    BranchSelectionNotImplementedError,
    CryoToolBoxFutureWarning,
    _HAS_QMASS,
)
from tests.common import ht, setUpModule, u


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
