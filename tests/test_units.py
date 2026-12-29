"""Units, standard conditions, default air state and effects of the import."""

import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

import CryoToolBox as ctb
from tests.common import ApproxTestCase, Q_, known_defect, setUpModule, u


class StandardConditionsTest(ApproxTestCase):
    def test_standard_conditions(self):
        """1 psi is 6894.757 Pa; degF to K is (F + 459.67)/1.8."""
        for name, expected in {
            "T_NTP": (68 + 459.67) / 1.8 * u.K,  # 293.15 K, 20 degC
            "P_NTP": 14.696 * 6894.757 * u.Pa,  # 1 atm
            "T_MSC": 288.15 * u.K,  # 15 degC
            "P_MSC": 101325 * u.Pa,
            "T_STD": (60 + 459.67) / 1.8 * u.K,  # 288.71 K
            "P_STD": 14.7 * 6894.757 * u.Pa,
        }.items():
            with self.subTest(name=name):
                self.assertApproxEqual(expected, getattr(ctb, name), 1e-6)

    def test_air(self):
        """Dry air at 20 degC and 1 atm: 1.204 kg/m3, 28.96 g/mol."""
        self.assertApproxEqual(293.15 * u.K, ctb.AIR.T, 1e-6)
        self.assertApproxEqual(1 * u.atm, ctb.AIR.P, 1e-5)
        self.assertApproxEqual(1.204 * u.kg / u.m**3, ctb.AIR.Dmass, 1e-3)
        self.assertApproxEqual(28.96, ctb.AIR.M, 1e-3)

    @known_defect("THM-9")
    def test_changing_AIR_does_not_shift_results(self):
        """Refusing the change is as good as not being affected by it."""

        def restore():
            try:
                ctb.AIR.update_kw(P=ctb.P_NTP, T=ctb.T_NTP)
            except Exception:
                pass  # AIR is protected, so there is nothing to restore

        helium = ctb.ThermState("helium", P=ctb.P_NTP, T=ctb.T_NTP)
        before = ctb.flow.to_scfma(1 * u.g / u.s, helium)
        self.addCleanup(restore)
        try:
            ctb.AIR.update_kw(P=5 * u.bar, T=ctb.T_NTP)
        except Exception:
            return
        after = ctb.flow.to_scfma(1 * u.g / u.s, helium)
        self.assertApproxEqual(before, after, 1e-6)


class GaugePressureTest(ApproxTestCase):
    """psig is measured from 14.696 psi."""

    def test_gauge_to_absolute(self):
        for gauge in (-14, 0, 100):
            with self.subTest(gauge=gauge):
                self.assertApproxEqual(
                    (gauge + 14.696) * 6894.757 * u.Pa, Q_(gauge, u.psig), 1e-6
                )

    def test_absolute_to_gauge(self):
        self.assertAlmostEqual(100, Q_(114.696, u.psi).m_as(u.psig), places=6)
        self.assertAlmostEqual(0, Q_(14.696, u.psi).m_as(u.psig), places=6)

    def test_pressure_difference(self):
        """psid has no offset."""
        self.assertApproxEqual(10 * 6894.757 * u.Pa, 10 * u.psid, 1e-6)

    def test_gauge_pressure_sets_the_state(self):
        """Nitrogen at 0 psig boils at the normal boiling point, 77.355 K."""
        nitrogen = ctb.ThermState("nitrogen", P=Q_(0, u.psig), Q=0)
        self.assertApproxEqual(101325 * u.Pa, nitrogen.P, 1e-5)
        self.assertApproxEqual(77.355 * u.K, nitrogen.T, 1e-4)


HOST_PROGRAM = """
import json
import logging

import pint

host_handler = logging.NullHandler()
logging.getLogger().addHandler(host_handler)
host_logger = logging.getLogger("host")
host_registry = pint.get_application_registry().get()
before = host_logger.disabled

import CryoToolBox

print(json.dumps({
    "package": CryoToolBox.__file__,
    "disabled before": before,
    "disabled after": host_logger.disabled,
    "handler kept": host_handler in logging.getLogger().handlers,
    "registry kept": pint.get_application_registry().get() is host_registry,
}))
"""


class ImportTest(unittest.TestCase):
    """Import the package in another process that has its own settings."""

    @classmethod
    def setUpClass(cls):
        root = Path(ctb.__file__).resolve().parents[1]
        environment = dict(os.environ)
        environment["PYTHONPATH"] = os.pathsep.join(
            [str(root), *filter(None, sys.path)]
        )
        cls.process = subprocess.run(
            [sys.executable, "-c", HOST_PROGRAM],
            capture_output=True,
            text=True,
            env=environment,
        )
        lines = cls.process.stdout.splitlines()
        cls.result = json.loads(lines[-1]) if lines else {}

    def test_import_in_host_program(self):
        """Precondition for the tests below."""
        self.assertEqual(0, self.process.returncode, self.process.stderr)
        self.assertTrue(os.path.samefile(ctb.__file__, self.result["package"]))
        self.assertFalse(self.result["disabled before"])

    @known_defect("THM-10")
    def test_import_does_not_disable_loggers(self):
        self.assertFalse(self.result["disabled after"])

    @known_defect("THM-10")
    def test_import_keeps_log_handlers(self):
        self.assertTrue(self.result["handler kept"])

    @known_defect("THM-11")
    def test_import_keeps_pint_registry(self):
        self.assertTrue(self.result["registry kept"])
