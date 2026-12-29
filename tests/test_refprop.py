"""Fluid properties with the optional REFPROP backend."""

import unittest

from tests.common import ht, setUpModule, skip_RP_test, u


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
