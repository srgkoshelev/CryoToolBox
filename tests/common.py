"""Shared helpers for the CryoToolBox test suite."""

import unittest
import warnings

import CryoToolBox as ctb
from CryoToolBox.cp_wrapper import CryoToolBoxFutureWarning

ht = ctb
u = ctb.ureg
Q_ = ctb.Q_

warnings.filterwarnings("ignore", category=CryoToolBoxFutureWarning)


def setUpModule():
    """Silence the transition warnings; import this name into a test module."""
    warnings.simplefilter("ignore", CryoToolBoxFutureWarning)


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


def _two_phase_viscosity():
    """CoolProp 8.1 and newer raise for the viscosity of a two-phase state."""
    try:
        ctb.ThermState("nitrogen", P=2 * u.bar, Q=0.5).viscosity
        return True
    except ValueError:
        return False


# Decision D3 of the development plan settles what the package does instead.
needs_two_phase_viscosity = unittest.skipUnless(
    _two_phase_viscosity(), "This CoolProp gives no two-phase viscosity (D3)."
)


def known_defect(finding):
    """Mark a test of correct behaviour that the package does not meet yet.

    ``finding`` is the ID in the development plan, for example ``"REL-1"``. The
    test must fail until the defect is fixed. Once it passes, unittest reports
    an unexpected success and the run fails, so the marker has to be removed
    together with the fix.
    """

    def mark(test):
        test.finding = finding
        return unittest.expectedFailure(test)

    return mark


class ApproxTestCase(unittest.TestCase):
    """Test case with a relative comparison that understands units."""

    def assertApproxEqual(self, data, calc, uncertainty=0.1):
        if isinstance(data, u.Quantity):
            calc = calc.to(data.units)
        # abs(data): with a negative value any result would pass otherwise.
        assert abs(data - calc) / abs(data) < uncertainty, (
            f"Calculated value {calc} is not within {uncertainty:.1%} of data "
            + f"value {data}"
        )
