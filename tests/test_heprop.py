"""Optional HEPROP backend."""

import os
import re
import tempfile
import unittest
import warnings
from math import inf, isnan, nan
from unittest import mock

import CoolProp.CoolProp as CP

import CryoToolBox as ctb
from CryoToolBox.cp_wrapper import CP_const_unit
from tests.common import known_defect, setUpModule, skip_HP_test, skip_RP_test, u


class HepropChecks:
    """Comparison of the HEPROP backend with another one."""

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


@unittest.skipIf(skip_HP_test, "Heprop failed to initialize, skipping Heprop tests.")
class Heprop(HepropChecks, unittest.TestCase):
    """The installed HEPROP library."""

    def test_all_parameters_match_heos(self):
        self.assert_backend_matches("HEOS")

    @unittest.skipIf(
        skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests."
    )
    def test_all_parameters_match_refprop(self):
        self.assert_backend_matches("REFPROP")


class HepropSetup(unittest.TestCase):
    """Behaviour without a usable library."""

    def test_fluid_name(self):
        self.assertRaises(
            ValueError,
            ctb.ThermState,
            "nitrogen",
            T=300 * u.K,
            P=1 * u.bar,
            backend="HEPROP",
        )

    def test_path_is_not_set(self):
        with mock.patch.dict(os.environ):
            os.environ.pop("HEPROPPATH", None)
            with self.assertRaises(OSError):
                ctb.ThermState("helium", backend="HEPROP")

    def test_file_is_missing_or_not_a_library(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "heprop.so")
            with mock.patch.dict(os.environ, HEPROPPATH=path):
                with self.assertRaises(OSError):
                    ctb.ThermState("helium", backend="HEPROP")
                with open(path, "w") as file:
                    file.write("not a library")
                with self.assertRaises(OSError):
                    ctb.ThermState("helium", backend="HEPROP")

    def test_library_without_heprop_function(self):
        with tempfile.NamedTemporaryFile() as file:
            with (
                mock.patch.dict(os.environ, HEPROPPATH=file.name),
                mock.patch("ctypes.CDLL", return_value=object()),
                self.assertRaises(OSError),
            ):
                ctb.ThermState("helium", backend="HEPROP")


def fake_heprop(code1, value1, code2, value2, unit, table, error):
    """Stand-in for the library function: helium from CoolProp, in SI units.

    It has the arguments of the real function and fills the three rows (state,
    saturated liquid, saturated vapor) in the column order the adapter expects.
    Whether the real library uses that order needs the real library to check.
    """
    inputs = {
        1: CP.iP,
        2: CP.iT,
        3: CP.iDmass,
        5: CP.iSmass,
        6: CP.iHmass,
        7: CP.iUmass,
        9: CP.iQ,
    }
    assert unit._obj.value == 1, "SI units expected"
    state = CP.AbstractState("HEOS", "helium")
    state.update(
        *CP.generate_update_pair(
            inputs[code1._obj.value],
            value1._obj.value,
            inputs[code2._obj.value],
            value2._obj.value,
        )
    )

    def fill(row, state):
        def get(output):
            try:
                return output()
            except ValueError:
                return nan

        D = state.rhomass()
        quality = state.Q()
        if not 0 <= quality <= 1:
            # The adapter takes 0 or less as liquid and 1 or more as gas.
            quality = -1 if D > state.rhomass_critical() else 2
        columns = {
            0: quality,
            1: state.p(),
            2: state.T(),
            3: D,
            5: get(state.compressibility_factor),
            8: state.smass(),
            9: state.hmass(),
            14: get(state.cpmass),
            15: get(state.cvmass),
            17: get(lambda: state.T() * state.isobaric_expansion_coefficient()),
            19: get(state.isothermal_compressibility),
            20: get(state.speed_sound),
            24: get(
                lambda: -D * state.first_partial_deriv(CP.iHmass, CP.iDmass, CP.iP)
            ),
            25: get(state.viscosity),
            26: get(state.conductivity),
            27: get(state.Prandtl),
            29: get(state.surface_tension),
        }
        for column, value in columns.items():
            table[42 * row + column] = value

    fill(0, state)
    if 0 <= state.Q() <= 1:
        for row, quality in ((1, 0), (2, 1)):
            saturated = CP.AbstractState("HEOS", "helium")
            saturated.update(CP.PQ_INPUTS, state.p(), quality)
            fill(row, saturated)


def fake_library(function, symbol="HEPROP"):
    """Make the backend load an object with only the given function."""
    library = type("Library", (), {symbol: staticmethod(function)})()
    return mock.patch("CryoToolBox.heprop_state._init_he", return_value=library)


class HepropAdapter(HepropChecks, unittest.TestCase):
    """The adapter between ThermState and a stand-in library.

    This checks names, unit conversions and input pairs, not HEPROP itself.
    """

    def setUp(self):
        patch = fake_library(fake_heprop)
        patch.start()
        self.addCleanup(patch.stop)

    def test_all_parameters_match_heos(self):
        self.assert_backend_matches("HEOS")

    def test_enthalpy_and_entropy(self):
        """The stand-in has the same reference state, so these must agree too."""
        heprop = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)
        reference = ctb.ThermState("helium", P=1 * u.bar, T=300 * u.K)
        for name in ("Hmass", "Hmolar", "Smass", "Smolar"):
            self.assert_property_close(heprop, reference, name, 1e-5)
            with self.subTest(get_si=name):
                ratio = heprop.get_si(name) / reference.get_si(name)
                self.assertAlmostEqual(ratio, 1, delta=1e-5)

    def test_values_below_10_K(self):
        """Dense helium at 3 bar and 6 K, where ideal gas shortcuts are wrong."""
        heprop = ctb.ThermState("helium", backend="HEPROP", P=3 * u.bar, T=6 * u.K)
        reference = ctb.ThermState("helium", P=3 * u.bar, T=6 * u.K)
        for name, tolerance in self.comparable_properties.items():
            self.assert_property_close(heprop, reference, name, tolerance)

    def test_get_si_matches_properties(self):
        """get_si and the properties read the library table in separate code."""
        gas = ctb.ThermState("helium", backend="HEPROP", P=3 * u.bar, T=6 * u.K)
        boiling = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, Q=0.4)
        checks = [
            (gas, name)
            for name in (*self.comparable_properties, "T_min", "T_max", "P_max")
            if name in CP_const_unit
            # The adapter has no get_si output for these fluid constants.
            and name not in ("molar_mass", "gas_constant")
            and not name.endswith("_critical")
        ]
        for state, name in [*checks, (boiling, "surface_tension")]:
            with self.subTest(name=name):
                value = getattr(state, name)
                if isinstance(value, u.Quantity):
                    value = value.m_as(CP_const_unit[name][1])
                self.assertAlmostEqual(state.get_si(name) / value, 1, delta=1e-6)

    def test_every_input_pair(self):
        """Each value must reach the library under its own code, per mass.

        The names come from CoolProp's constants, for example DmolarQ_INPUTS.
        """
        codes = {"P": 1, "T": 2, "D": 3, "S": 5, "H": 6, "U": 7, "Q": 9}
        M = 4.002602e-3  # kg/mol
        calls = []

        def recorder(code1, value1, code2, value2, unit, table, error):
            calls.append(
                {
                    code1._obj.value: value1._obj.value,
                    code2._obj.value: value2._obj.value,
                }
            )

        with fake_library(recorder):
            adapter = ctb.ThermState("helium", backend="HEPROP")._AbstractState
        for constant in filter(lambda name: name.endswith("_INPUTS"), dir(CP)):
            names = re.findall(r"[DHSU](?:mass|molar)|Qmass|[PTQ]", constant[:-7])
            with self.subTest(constant):
                expected = {}
                for name, value in zip(names, (2.0, 3.0), strict=True):
                    if name.endswith("molar"):
                        value = value * M if name == "Dmolar" else value / M
                    expected[codes[name[0]]] = value
                adapter.update(getattr(CP, constant), 2.0, 3.0)
                call = calls[-1]
                self.assertEqual(expected.keys(), call.keys())
                for code, value in expected.items():
                    self.assertAlmostEqual(call[code] / value, 1, delta=1e-6)

    def test_input_pairs(self):
        """Mass and molar inputs in both orders lead back to 3 bar and 20 K."""
        reference = ctb.ThermState("helium", P=3 * u.bar, T=20 * u.K)
        for first, second in (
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
            ("Hmolar", "Smolar"),
            ("Dmass", "Hmass"),
            ("Dmolar", "Hmolar"),
            ("Dmass", "Smass"),
            ("Dmolar", "Smolar"),
            ("Dmass", "Umass"),
            ("Dmolar", "Umolar"),
        ):
            for names in ((first, second), (second, first)):
                with self.subTest(names=names):
                    heprop = ctb.ThermState("helium", backend="HEPROP")
                    values = [reference.get_si(name) for name in names]
                    heprop.update_si(names[0], values[0], names[1], values[1])
                    self.assert_property_close(heprop, reference, "P", 1e-4)
                    self.assert_property_close(heprop, reference, "T", 1e-4)

    def test_quality_inputs(self):
        """Helium at 1 bar, 40 % vapor."""
        reference = ctb.ThermState("helium", P=1 * u.bar, Q=0.4)
        for given in ("P", "T"):
            for quality in ("Q", "Qmass"):
                with self.subTest(given=given, quality=quality):
                    heprop = ctb.ThermState("helium", backend="HEPROP")
                    heprop.update_si(quality, 0.4, given, reference.get_si(given))
                    for name in ("P", "T", "Q", "Qmass", "Dmass"):
                        self.assert_property_close(heprop, reference, name, 1e-4)

    def test_phase_regions(self):
        """Critical point of helium: 5.195 K and 2.28 bar."""
        for T, P in (
            (3, 1),  # liquid
            (10, 10),  # above both
            (300, 1),  # above critical temperature only
            (4, 5),  # above critical pressure only
            (5, 0.5),  # gas
        ):
            with self.subTest(T=T, P=P):
                heprop = ctb.ThermState(
                    "helium", backend="HEPROP", T=T * u.K, P=P * u.bar
                )
                reference = ctb.ThermState("helium", T=T * u.K, P=P * u.bar)
                self.assertEqual(int(reference.phase), int(heprop.phase))
        two_phase = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, Q=0.4)
        self.assertEqual(6, int(two_phase.phase))

    def test_saturated_outputs(self):
        """Helium at 1 atm against CoolProp's saturated liquid and vapor."""
        state = ctb.ThermState("helium", backend="HEPROP", P=1 * u.atm, Q=0.4)
        adapter = state._AbstractState
        for quality, saturated_output in (
            (0, adapter.saturated_liquid_keyed_output),
            (1, adapter.saturated_vapor_keyed_output),
        ):
            for name in ("T", "Dmass", "Hmass"):
                with self.subTest(quality=quality, name=name):
                    expected = CP.PropsSI(name, "P", 101325, "Q", quality, "helium")
                    value = saturated_output(getattr(CP, "i" + name))
                    self.assertAlmostEqual(value / expected, 1, delta=1e-6)

    def test_two_phase_viscosity(self):
        for model in ("cicchitti", "mcadams", "dukler"):
            for Q in (0, 0.4, 1):
                with self.subTest(model=model, Q=Q):
                    heprop, reference = (
                        ctb.two_phase_viscosity(
                            ctb.ThermState("helium", backend=backend, P=1 * u.bar, Q=Q),
                            model,
                        )
                        for backend in ("HEPROP", "HEOS")
                    )
                    self.assertAlmostEqual((heprop / reference).m_as(""), 1, delta=1e-6)

    def test_lambda_point(self):
        """The lower limit of the vapor pressure curve: 2.177 K and 5.04 kPa."""
        state = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)
        self.assertAlmostEqual(2.177, state.T_triple.m_as(u.K), delta=0.002)
        self.assertAlmostEqual(5.04, state.P_triple.m_as(u.kPa), delta=0.02)

    @known_defect("THM-22")
    def test_lambda_pressure_before_first_update(self):
        """A constant of the fluid must not depend on the state being set."""
        state = ctb.ThermState("helium", backend="HEPROP")
        self.assertAlmostEqual(5.04, state.P_triple.m_as(u.kPa), delta=0.02)

    def test_unsupported_requests(self):
        state = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)
        with self.assertRaises(ValueError):
            _ = state.surface_tension
        with self.assertRaises(ValueError):
            state.get_si("surface_tension")
        with self.assertRaises(ValueError):
            state._AbstractState.keyed_output(CP.iGWP100)
        with self.assertRaises(ValueError):
            state._AbstractState.saturation_ancillary(CP.iP, 0, CP.iDmass, 1.0)
        with self.assertRaises(ValueError):
            state._AbstractState.update(-1, 1.0, 1.0)

    def test_lower_case_function_name(self):
        """Fortran builds export heprop_ instead of HEPROP."""
        with fake_library(fake_heprop, symbol="heprop_"):
            state = ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)
        self.assertAlmostEqual(300, state.T.m_as(u.K), delta=1e-3)

    def test_library_call_fails(self):
        def failing(*arguments):
            raise RuntimeError("crash")

        with fake_library(failing), self.assertRaises(OSError):
            ctb.ThermState("helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K)

    @known_defect("THM-12")
    def test_library_reports_an_error(self):
        """A call that fills nothing must not give a state of zeros.

        The code -1 follows the usual convention of negative error codes; confirm
        it with the real library.
        """

        def failing(code1, value1, code2, value2, unit, table, error):
            error._obj.value = -1

        with fake_library(failing), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # division by zero
            try:
                state = ctb.ThermState(
                    "helium", backend="HEPROP", P=1 * u.bar, T=300 * u.K
                )
                density = state.Dmass.m_as(u.kg / u.m**3)
            except Exception:
                return
        self.assertTrue(isnan(density), f"density {density} kg/m3 after an error")
