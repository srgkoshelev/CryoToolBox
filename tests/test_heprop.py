"""Optional HEPROP backend."""

import unittest
from math import inf

import CryoToolBox as ctb
from tests.common import setUpModule, skip_HP_test, skip_RP_test, u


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
