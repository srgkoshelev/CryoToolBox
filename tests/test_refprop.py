"""Fluid properties with the optional REFPROP backend."""

import unittest

from tests.common import (
    ApproxTestCase,
    ht,
    known_defect,
    setUpModule,
    skip_RP_test,
    u,
)


@unittest.skipIf(skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests.")
class RefPropTest(unittest.TestCase):
    """Verify fluid properties are calculated accurately.

    Tests borrowed from pyrefprop package. The reference values were made with an
    older REFPROP; where REFPROP 10 uses a newer equation, the test says so.
    """

    criteria = 0.00001  # NIST acceptance criteria

    def assertNIST(self, nist, calc, criteria=None):
        criteria = criteria or self.criteria
        assert abs((nist - calc) / nist) < criteria, (
            f"Calculated value {calc} is not within {criteria:%} of NIST value "
            + f"{nist}"
        )

    def make_air_mixture(self):
        """Air of REFPROP's AIR.MIX file.

        The reference values belong to this mixture. The name "air" loads the
        single-fluid model AIR.PPF instead, with M = 28.96546 g/mol.
        """
        fluid = ht.ThermState("nitrogen&argon&oxygen", backend="REFPROP")
        fluid.set_mole_fractions(0.7812, 0.0092, 0.2096)
        return fluid

    def test_two_phase_viscosity(self):
        """Neon, which CoolProp has no viscosity for."""
        liquid, vapor, fluid = (
            ht.ThermState("neon", backend="REFPROP", P=1.2 * u.bar, Q=Q)
            for Q in (0, 1, 0.3)
        )
        self.assertNIST(
            (0.3 * vapor.viscosity + 0.7 * liquid.viscosity).m_as(u.Pa * u.s),
            ht.two_phase_viscosity(fluid).m_as(u.Pa * u.s),
            criteria=1e-6,
        )

    def test_two_phase_viscosity_of_mixture(self):
        """Liquid and vapor differ in composition, and Q in mass and moles.

        The phases are set up again as separate fluids.
        """
        fluid = ht.ThermState("nitrogen&oxygen", backend="REFPROP")
        fluid.set_mole_fractions(0.79, 0.21)
        fluid.update_kw(P=1 * u.atm, Q=0.3)
        state = fluid._AbstractState
        mu = []
        for Q, fractions in (
            (0, state.mole_fractions_liquid()),
            (1, state.mole_fractions_vapor()),
        ):
            phase = ht.ThermState("nitrogen&oxygen", backend="REFPROP")
            phase.set_mole_fractions(*fractions)
            phase.update_kw(P=1 * u.atm, Q=Q)
            mu.append((phase.viscosity.m_as(u.Pa * u.s), phase.M))
        (mu_l, M_l), (mu_g, M_g) = mu
        x = 0.3 * M_g / (0.3 * M_g + 0.7 * M_l)
        self.assertNIST(
            x * mu_g + (1 - x) * mu_l,
            ht.two_phase_viscosity(fluid).m_as(u.Pa * u.s),
            criteria=1e-6,
        )

    def test_air(self):
        self.assertNIST(28.958600656, self.make_air_mixture().M)

    def test_air_single_fluid_model(self):
        """The two air models differ by 0.02 % in molar mass and density."""
        fluid = ht.ThermState("air", backend="REFPROP")
        self.assertNIST(28.958600656, fluid.M, criteria=5e-4)
        fluid.update_kw(P=14.7 * u.psi, T=ht.Q_(70, u.degF))
        self.assertNIST(
            0.0749156384666842, fluid.Dmass.m_as(u.lb / u.ft**3), criteria=5e-4
        )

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

    def test_air_density(self):
        fluid = self.make_air_mixture()
        T = (((70 - 32) * 5 / 9) + 273.15) * u.K
        P = 14.7 / 14.50377377 * (10**5) / 1000 * u.kPa
        fluid.update_kw(P=P, T=T)
        self.assertNIST(
            0.0749156384666842,
            fluid.Dmolar.to(u.mol / u.L).magnitude * fluid.M * 0.062427974,
        )

    def test_freon_mixture(self):
        """The reference value uses the IIR reference state for the mixture.

        That is h = 200 kJ/kg and s = 1 kJ/(kg*K) for the saturated liquid
        mixture at 0 degC. CoolProp applies it to each component instead, so both
        the entropy input and the enthalpy output are shifted here.
        """
        fluid = ht.ThermState("R32&R125", backend="REFPROP")
        fluid.set_mole_fractions(0.3, 0.7)
        fluid.update_kw(T=273.15 * u.K, Q=0)
        h_shift = 200 * u.kJ / u.kg * fluid.molar_mass - fluid.Hmolar
        s_shift = 1 * u.kJ / (u.kg * u.K) * fluid.molar_mass - fluid.Smolar

        P = 10 * 1000 * u.kPa
        Smolar = 110 * u.J / (u.mol * u.K)
        fluid.update_kw(P=P, Smolar=Smolar - s_shift)
        self.assertNIST(
            23643.993624382, (fluid.Hmolar + h_shift).to(u.J / u.mol).magnitude
        )

    def test_ethane_butane(self):
        """The reference value is for equal masses, not equal moles."""
        fluid = ht.ThermState("ethane&butane", backend="REFPROP")
        fluid.set_mass_fractions(0.5, 0.5)
        Dmolar = 30 * 0.45359237 / 0.028316846592 / fluid.M * u.mol / u.L
        Hmolar = 283 * 1.05435026448889 / 0.45359237 * fluid.M * u.J / u.mol
        fluid.update_kw(Dmolar=Dmolar, Hmolar=Hmolar)
        self.assertNIST(298.431320311048, fluid.T.to(u.degF).magnitude)

    def test_ammonia_water(self):
        """REFPROP 10 is 0.08 % lower than the reference value.

        Since the reference was made, REFPROP changed the ammonia equation (now Gao
        et al., 2018) and the mixture model (now Bell et al., 2018). Taking the
        composition by mass instead of by mole would change the result by 0.5 %.
        """
        fluid = ht.ThermState("ammonia&water", backend="REFPROP")
        fluid.set_mole_fractions(0.4, 0.6)
        T = (((300 - 32) * 5 / 9) + 273.15) * u.K
        P = 10000 / 14.50377377 * (10**5) / 1000 * u.kPa
        fluid.update_kw(T=T, P=P)
        self.assertNIST(
            5536.79144924071,
            fluid.speed_sound.to(u.m / u.s).magnitude * 1000 / 25.4 / 12,
            criteria=2e-3,
        )

    def test_octane(self):
        """REFPROP 10 has a new octane equation, 0.23 % lower here.

        The reference value belongs to Span and Wagner (2003). REFPROP 10 with
        that equation gives 319.166 J/g; its default is Beckmueller et al. (2018).
        """
        fluid = ht.ThermState("octane", backend="REFPROP")
        T = (100 + 273.15) * u.K
        fluid.update_kw(T=T, Q=0)
        self.assertNIST(
            319.167499870568,
            fluid.latent_heat.to(u.J / u.g).magnitude,
            criteria=5e-3,
        )

    # R410A is R32 and R125 in equal masses. The reference values are the
    # composition stored in REFPROP's R410A.MIX file.
    def test_R410A_mole_fraction(self):
        fluid = ht.ThermState("R32&R125", backend="REFPROP")
        fluid.set_mass_fractions(0.5, 0.5)
        self.assertNIST(0.697614699375863, fluid.mole_fractions[0])

    def test_R410A_mass_fraction(self):
        fluid = ht.ThermState("R32&R125", backend="REFPROP")
        fluid.set_mole_fractions(0.697614699375863, 0.302385300624137)
        self.assertNIST(0.5, fluid.mass_fractions[0])

    def test_R410A_mixture_file(self):
        """CoolProp 8.0 finds the .MIX file but not the fluid files it names."""
        try:
            fluid = ht.ThermState("R410A.MIX", backend="REFPROP")
        except ValueError as error:
            self.skipTest(f"CoolProp cannot load REFPROP mixture files: {error}")
        self.assertNIST(0.697614699375863, fluid.mole_fractions[0])
        self.assertNIST(0.5, fluid.mass_fractions[0])


@unittest.skipIf(skip_RP_test, "REFPROP failed to initialize, skipping REFPROP tests.")
class RefPropStateTest(ApproxTestCase):
    """Copies and saturation properties with the REFPROP backend."""

    def make_mixture(self, **state_parameters):
        """Return 0.79 mol nitrogen and 0.21 mol oxygen."""
        mixture = ht.ThermState("nitrogen&oxygen", backend="REFPROP")
        mixture.set_mole_fractions(0.79, 0.21)
        mixture.update_kw(**state_parameters)
        return mixture

    def test_nitrogen_boiling_point(self):
        """77.355 K at 1 atm, 199.18 kJ/kg (NIST Chemistry WebBook)."""
        liquid = ht.ThermState("nitrogen", backend="REFPROP", P=1 * u.atm, Q=0)
        self.assertApproxEqual(77.355 * u.K, liquid.T_sat, 1e-4)
        self.assertApproxEqual(1 * u.atm, liquid.P_sat, 1e-3)
        self.assertApproxEqual(199.18 * u.kJ / u.kg, liquid.latent_heat, 1e-3)

    def test_reducing_pressure(self):
        """For a pure fluid it is the critical pressure: 3.3958 MPa."""
        nitrogen = ht.ThermState("nitrogen", backend="REFPROP")
        self.assertApproxEqual(3.3958 * u.MPa, nitrogen.P_reducing, 1e-3)

    def test_copy_pure_fluid(self):
        state = ht.ThermState("nitrogen", backend="REFPROP", P=5 * u.bar, T=100 * u.K)
        copied = state.copy()
        self.assertApproxEqual(state.Dmass, copied.Dmass, 1e-6)
        self.assertApproxEqual(5 * u.bar, copied.P, 1e-6)

    def test_mixture_density(self):
        """Precondition for the tests below. Ideal gas, D = P*M/(R*T)."""
        mixture = self.make_mixture(P=1 * u.bar, T=300 * u.K)
        M = 0.79 * 28.0134 + 0.21 * 31.9988
        ideal = 1e5 * M * 1e-3 / (8.314462618 * 300) * u.kg / u.m**3
        self.assertApproxEqual(ideal, mixture.Dmass, 1e-3)
        self.assertAlmostEqual(0.79, mixture.mole_fractions[0])

    @known_defect("THM-1")
    def test_copy_keeps_composition(self):
        copied = self.make_mixture(P=1 * u.bar, T=300 * u.K).copy()
        self.assertEqual(2, len(copied.mole_fractions))
        self.assertAlmostEqual(0.79, copied.mole_fractions[0])

    @known_defect("THM-1")
    def test_to_standard_keeps_composition(self):
        """Ideal gas density at 20 degC and 1 atm; pure nitrogen is 3 % lighter."""
        state = self.make_mixture(P=1 * u.bar, T=300 * u.K)
        M = 0.79 * 28.0134 + 0.21 * 31.9988
        ideal = 101325 * M * 1e-3 / (8.314462618 * 293.15) * u.kg / u.m**3
        self.assertApproxEqual(ideal, state.to_standard("NTP").Dmass, 1e-3)

    def test_mixture_boils_between_bubble_and_dew_points(self):
        """Precondition for the test below, near 1 bar: 78.76 K and 81.56 K.

        Pure nitrogen boils at 77.24 K, below both.
        """
        bubble = self.make_mixture(P=1 * u.bar, Q=0).T
        dew = self.make_mixture(P=1 * u.bar, Q=1).T
        nitrogen = ht.ThermState("nitrogen", backend="REFPROP", P=1 * u.bar, Q=0).T
        self.assertLess(nitrogen + 1 * u.K, bubble)
        self.assertLess(bubble + 1 * u.K, dew)

    @known_defect("THM-1")
    def test_T_sat_of_mixture_is_not_that_of_first_component(self):
        """Any answer from bubble to dew point is accepted, or an exception."""
        bubble = self.make_mixture(P=1 * u.bar, Q=0).T
        dew = self.make_mixture(P=1 * u.bar, Q=1).T
        mixture = self.make_mixture(P=1 * u.bar, T=300 * u.K)
        try:
            T_sat = mixture.T_sat
        except Exception:
            return
        self.assertGreater(T_sat, bubble - 0.01 * u.K)
        self.assertLess(T_sat, dew + 0.01 * u.K)

    def test_hydrogen_and_air_load(self):
        """Precondition for the test below: ideal gas densities within 1 %."""
        for name, M in (("hydrogen", 2.016), ("air", 28.96)):
            state = ht.ThermState(name, backend="REFPROP", P=1 * u.bar, T=300 * u.K)
            ideal = 1e5 * M * 1e-3 / (8.314462618 * 300) * u.kg / u.m**3
            self.assertApproxEqual(ideal, state.Dmass, 0.01)

    @known_defect("THM-3")
    def test_copy_hydrogen(self):
        """REFPROP reports the name as "hydrogen (normal)", cut to 12 letters."""
        state = ht.ThermState("hydrogen", backend="REFPROP", P=1 * u.bar, T=300 * u.K)
        self.assertApproxEqual(state.Dmass, state.copy().Dmass, 1e-6)

    @known_defect("THM-3")
    def test_copy_air(self):
        """REFPROP reports the name as "air (dry)"."""
        state = ht.ThermState("air", backend="REFPROP", P=1 * u.bar, T=300 * u.K)
        self.assertApproxEqual(state.Dmass, state.copy().Dmass, 1e-6)

    @known_defect("THM-23")
    def test_mass_fractions_after_another_fluid(self):
        """Equal masses of nitrogen and oxygen are 53.3 % nitrogen by mole.

        REFPROP holds one fluid at a time; here helium was used in between.
        """
        mixture = ht.ThermState("nitrogen&oxygen", backend="REFPROP")
        ht.ThermState("helium", backend="REFPROP", P=1 * u.bar, T=300 * u.K)
        mixture.set_mass_fractions(0.5, 0.5)
        expected = (0.5 / 28.0134) / (0.5 / 28.0134 + 0.5 / 31.9988)
        self.assertApproxEqual(expected, mixture.mole_fractions[0], 1e-3)
