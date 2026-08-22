"""Minimal ISA-75.01.01 control-valve sizing using CryoToolBox.

The implemented scope is deliberately small: required ``Cv`` for a line-sized
valve, or one with directly attached concentric reducers/expanders, in fully
turbulent, single-phase liquid or compressible-fluid service.
Unsupported cases raise ``NotImplementedError`` instead of silently applying
an unsuitable correlation.
"""

from math import isfinite

from src.inputs import u, Q_, ctb
from scipy.optimize import root_scalar


# Practical units used by the Cv columns of ISA-75.01.01 Table 1.
CV_UNIT = u.gal / (u.min * u.psi**0.5)
KV_UNIT = u.m**3 / (u.h * u.bar**0.5)
Q_UNIT = u.m**3 / u.h
W_UNIT = u.kg / u.h
P_UNIT = u.bar
D_UNIT = u.mm
NU_UNIT = u.m**2 / u.s
RHO_UNIT = u.kg / u.m**3

# Table 1 gives numerical values after fixing the practical units above.
# Attaching the inferred units makes each ISA equation dimensionally complete.
N_1 = 0.865 * Q_UNIT / (CV_UNIT * P_UNIT**0.5)
N_2 = 2.14e-3 * CV_UNIT**2 / D_UNIT**4
N_4 = 7.60e-2 * NU_UNIT * CV_UNIT**0.5 / Q_UNIT
N_5 = 2.41e-3 * CV_UNIT**2 / D_UNIT**4
N_6 = 27.3 * W_UNIT / (CV_UNIT * (P_UNIT * RHO_UNIT) ** 0.5)
N_18 = 1.0 * CV_UNIT / D_UNIT**2


def _piping_losses(d, D1, D2):
    """Return total and upstream fitting loss coefficients."""
    ratio1 = d / D1
    ratio2 = d / D2
    zeta1 = 0.5 * (1 - ratio1**2) ** 2  # Equation 18
    zeta2 = (1 - ratio2**2) ** 2  # Equation 19
    zetaB1 = 1 - ratio1**4  # Equation 17
    zetaB2 = 1 - ratio2**4  # Equation 17
    return zeta1 + zeta2 + zetaB1 - zetaB2, zeta1 + zetaB1


def _piping_factors(Cv, d, FL, xT, sum_zeta, zeta_in):
    """Calculate ``FP``, ``FLP``, and ``xTP`` for a trial flow coefficient."""
    capacity = (Cv / d**2) ** 2
    FP = (1 + sum_zeta / N_2 * capacity) ** -0.5  # Equation 15
    FLP = FL / (1 + FL**2 * zeta_in / N_2 * capacity) ** 0.5  # Equation 21
    xTP = None
    if xT is not None:
        xTP = (xT / FP**2) / (1 + xT * zeta_in / N_5 * capacity)  # Equation 22
    return FP.to(u.dimensionless), FLP.to(u.dimensionless), xTP


def _Cv_bracket(d, sum_zeta):
    """Return the Annex C flow-coefficient search interval."""
    upper_quantity = 0.075 * N_18 * d**2  # Equation C.4
    if sum_zeta < 0 * u.dimensionless:
        singular_limit = 0.99 * d**2 * (-N_2 / sum_zeta) ** 0.5  # Equation C.5
        upper_quantity = min(upper_quantity, singular_limit)
    return 0 * CV_UNIT, upper_quantity.to(CV_UNIT)


def _solve_Cv(residual, d, sum_zeta):
    """Solve the attached-fitting flow residual using Annex C bounds."""
    lower, upper = _Cv_bracket(d, sum_zeta)

    def scalar_residual(Cv_magnitude):
        return float(residual(Cv_magnitude * CV_UNIT))

    lower_magnitude = lower.m_as(CV_UNIT)
    upper_magnitude = upper.m_as(CV_UNIT)
    residual_lower = scalar_residual(lower_magnitude)
    residual_upper = scalar_residual(upper_magnitude)
    if not isfinite(residual_lower) or not isfinite(residual_upper):
        raise ValueError("Could not evaluate the attached-fitting solver bracket.")
    if residual_lower * residual_upper > 0:
        raise ValueError(
            "The selected valve diameter and attached fittings cannot pass "
            "the required flow."
        )

    solution = root_scalar(
        scalar_residual,
        bracket=(lower_magnitude, upper_magnitude),
        method="brentq",
        xtol=1e-8,
        rtol=1e-10,
    )
    if not solution.converged:
        raise RuntimeError("Control-valve sizing solver did not converge.")
    return solution.root * CV_UNIT


def calculate_Cv(fluid, m_dot, deltaP, d, *, FL, Fd, xT=None, D1=None, D2=None):
    """Calculate required valve ``Cv`` per ANSI/ISA-75.01.01-2012.

    Parameters
    ----------
    fluid : CryoToolBox.ThermState
        Single-phase fluid at the upstream pressure and temperature.
    m_dot : pint.Quantity
        Required mass flow rate.
    deltaP : pint.Quantity
        Pressure drop across the valve, ``P1 - P2``.
    d : pint.Quantity
        Nominal valve diameter.
    FL, Fd : float or dimensionless pint.Quantity
        Manufacturer liquid-pressure-recovery and valve-style factors.
    xT : float or dimensionless pint.Quantity, optional
        Manufacturer pressure-differential-ratio factor. Required for
        compressible flow.
    D1, D2 : pint.Quantity, optional
        Upstream and downstream pipe diameters. A missing value defaults to
        ``d``. Values greater than ``d`` are treated as directly attached,
        short concentric reducers or expanders.

    Returns
    -------
    pint.Quantity
        Required flow coefficient in conventional ``Cv`` units.
    """
    W = m_dot
    P1 = fluid.P

    if W <= 0 * W_UNIT or d <= 0 * D_UNIT:
        raise ValueError("Mass flow and valve diameter must be positive.")
    if not 0 * P_UNIT < deltaP < P1:
        raise ValueError("deltaP must satisfy 0 < deltaP < upstream pressure.")
    if not 0 < FL <= 1 or not 0 < Fd <= 1:
        raise ValueError("FL and Fd must be in the interval (0, 1].")

    d = d.to(D_UNIT)
    D1 = d if D1 is None else D1.to(D_UNIT)
    D2 = d if D2 is None else D2.to(D_UNIT)
    if D1 <= 0 * D_UNIT or D2 <= 0 * D_UNIT:
        raise ValueError("Pipe diameters must be positive.")
    if D1 < d or D2 < d:
        raise NotImplementedError(
            "Attached-fitting sizing requires pipe diameters greater than or "
            "equal to the valve diameter."
        )
    has_fittings = any(abs(D - d) > 1e-12 * d for D in (D1, D2))
    if has_fittings:
        sum_zeta, zeta_in = _piping_losses(d, D1, D2)

    fractions = getattr(fluid, "mole_fractions", (1.0,))
    if len(fractions) > 1:
        raise NotImplementedError("Fluid mixtures are not implemented.")

    phase = int(fluid.phase)
    rho1 = fluid.Dmass
    Q = W / rho1

    if phase in (0,):  # Subcritical liquid
        Pv = fluid.P_sat
        Pc = fluid.P_critical
        FF = 0.96 - 0.28 * (Pv / Pc) ** 0.5  # Equation 4
        rho_water = ctb.ThermState("water", T=ctb.T_MSC, P=ctb.P_MSC).Dmass
        specific_gravity = rho1 / rho_water
        pressure_term = P1 - FF * Pv
        if not has_fittings:
            deltaP_choked = FL**2 * pressure_term  # Equation 3
            deltaP_sizing = min(deltaP, deltaP_choked)  # Equation 2
            Cv = (Q / (N_1 * (deltaP_sizing / specific_gravity) ** 0.5)).to(CV_UNIT)
        else:

            def residual(Cv_trial):
                FP, FLP, _ = _piping_factors(Cv_trial, d, FL, None, sum_zeta, zeta_in)
                deltaP_choked = (FLP / FP) ** 2 * pressure_term  # Equation 3
                deltaP_sizing = min(deltaP, deltaP_choked)  # Equation 2
                Q_calculated = (
                    N_1 * FP * Cv_trial * (deltaP_sizing / specific_gravity) ** 0.5
                )
                return (Q_calculated - Q) / Q

            Cv = _solve_Cv(residual, d, sum_zeta)
    elif phase in (1, 2, 3, 5):  # Supercritical fluid/gas or subcritical gas
        if xT is None:
            raise ValueError("xT is required for compressible flow.")
        if xT <= 0 * u.dimensionless:
            raise ValueError("xT must be positive.")
        if xT > 0.84 * u.dimensionless:
            raise NotImplementedError(
                "xT > 0.84 requires unsupported specialized sizing."
            )
        gamma = fluid.gamma
        if not 1.08 < gamma < 1.65:
            raise ValueError(
                f"Compressible sizing requires 1.08 < gamma < 1.65, got {gamma}."
            )
        Fgamma = gamma / 1.4
        x = deltaP / P1
        if not has_fittings:
            x_choked = Fgamma * xT  # Equations 10-11
            x_sizing = min(x, x_choked)  # Equations 8-9
            Y = 1 - x_sizing / (3 * x_choked)  # Equation 12
            Cv = (W / (N_6 * Y * (x_sizing * P1 * rho1) ** 0.5)).to(
                CV_UNIT
            )  # Equation 5
        else:

            def residual(Cv_trial):
                FP, _, xTP = _piping_factors(Cv_trial, d, FL, xT, sum_zeta, zeta_in)
                x_choked = Fgamma * xTP  # Equations 10-11
                x_sizing = min(x, x_choked)  # Equations 8-9
                Y = 1 - x_sizing / (3 * x_choked)  # Equation 12
                W_calculated = N_6 * FP * Cv_trial * Y * (x_sizing * P1 * rho1) ** 0.5
                return (W_calculated - W) / W

            Cv = _solve_Cv(residual, d, sum_zeta)
    else:
        raise NotImplementedError(
            f"ISA sizing is not implemented for CTB phase {phase}."
        )

    nu = fluid.viscosity / fluid.Dmass
    ReV = (
        N_4
        * Fd
        * Q
        / (nu * (Cv * FL) ** 0.5)
        * (FL**2 * Cv**2 / (N_2 * d**4) + 1) ** 0.25
    )  # Equation 23
    if ReV < 10_000 * u.dimensionless:
        raise NotImplementedError(
            "Non-turbulent sizing (ReV < 10,000) is not implemented."
        )
    if Cv / (N_18 * d**2) >= 0.047 * u.dimensionless:
        raise ValueError("Calculated Cv is outside the scope of ISA-75.01.01.")
    return Cv


# Reference tests from ANSI/ISA-75.01.01-2012 Annex E.


def test_example_1_liquid_non_choked():
    fluid = ctb.ThermState("water", T=363 * u.K, P=680 * u.kPa)
    m_dot = 360 * u.m**3 / u.h * fluid.Dmass
    Cv = calculate_Cv(fluid, m_dot, 460 * u.kPa, 150 * u.mm, FL=0.90, Fd=0.46)
    _assert_close(Cv, 165 * KV_UNIT, rel_tol=5e-3)


def test_example_2_liquid_choked():
    fluid = ctb.ThermState("water", T=363 * u.K, P=680 * u.kPa)
    m_dot = 360 * u.m**3 / u.h * fluid.Dmass
    Cv = calculate_Cv(fluid, m_dot, 460 * u.kPa, 100 * u.mm, FL=0.60, Fd=0.98)
    _assert_close(Cv, 238 * KV_UNIT, rel_tol=5e-3)


def test_example_3_gas_non_choked():
    fluid = ctb.ThermState("CO2", T=433 * u.K, P=680 * u.kPa)
    fluid_std = ctb.ThermState("CO2", P=101.325 * u.kPa, T=273 * u.K)
    m_dot = 3_800 * u.m**3 / u.h * fluid_std.Dmass
    deltaP = fluid.P - 450 * u.kPa
    xT = 0.60 * u.dimensionless
    Cv = calculate_Cv(fluid, m_dot, deltaP, 100 * u.mm, FL=0.85, Fd=0.42, xT=xT)
    # Equation 6 value for the Annex E process data at gamma = 1.30.
    _assert_close(Cv, 67.2 * KV_UNIT, rel_tol=5e-2)


def test_example_4_gas_choked():
    fluid = ctb.ThermState("CO2", T=433 * u.K, P=680 * u.kPa)
    fluid_std = ctb.ThermState("CO2", P=101.325 * u.kPa, T=273 * u.K)
    m_dot = 3_800 * u.m**3 / u.h * fluid_std.Dmass
    deltaP = fluid.P - 250 * u.kPa
    xT = 0.60 * u.dimensionless
    Cv = calculate_Cv(fluid, m_dot, deltaP, 100 * u.mm, FL=0.85, Fd=0.42, xT=xT)
    # Equation 6 value for the Annex E process data at gamma = 1.30.
    _assert_close(Cv, 62.6 * KV_UNIT, rel_tol=5e-2)


def test_example_5_liquid_choked_with_fittings():
    class Fluid:
        P = 3550 * u.kPa
        Dmass = 780 * u.kg / u.m**3
        P_sat = 4 * u.kPa
        P_critical = 22120 * u.kPa
        viscosity = 1 * u.mPa * u.s
        phase = 0
        mole_fractions = (1.0,)

    fluid = Fluid()
    # The worked calculation uses 750 m3/h and deltaP = 2240 kPa, despite the
    # process-data table listing 150 m3/h and P2 = 2240 kPa.
    m_dot = 750 * u.m**3 / u.h * fluid.Dmass
    Cv = calculate_Cv(
        fluid,
        m_dot,
        2240 * u.kPa,
        101.6 * u.mm,
        FL=0.725,
        Fd=0.70,
        D1=154.1 * u.mm,
        D2=202.7 * u.mm,
    )
    _assert_close(Cv, 183.7 * CV_UNIT, rel_tol=2e-2)


def test_example_5_piping_factors():
    d = 101.6 * u.mm
    sum_zeta, zeta_in = _piping_losses(d, 154.1 * u.mm, 202.7 * u.mm)
    FP, FLP, _ = _piping_factors(387.096 * CV_UNIT, d, 0.576, None, sum_zeta, zeta_in)
    _assert_close(sum_zeta, 0.595 * u.dimensionless, rel_tol=1e-3)
    _assert_close(zeta_in, 0.971 * u.dimensionless, rel_tol=1e-3)
    _assert_close(FP, 0.848 * u.dimensionless, rel_tol=1e-3)
    _assert_close(FLP, 0.523 * u.dimensionless, rel_tol=1e-3)


def test_gas_with_attached_fittings():
    fluid = ctb.ThermState("CO2", T=433 * u.K, P=680 * u.kPa)
    fluid_std = ctb.ThermState("CO2", P=101.325 * u.kPa, T=273 * u.K)
    m_dot = 3_800 * u.m**3 / u.h * fluid_std.Dmass
    Cv = calculate_Cv(
        fluid,
        m_dot,
        230 * u.kPa,
        100 * u.mm,
        FL=0.85,
        Fd=0.42,
        xT=0.60 * u.dimensionless,
        D1=150 * u.mm,
        D2=150 * u.mm,
    )
    _assert_close(Cv, 68.5 * KV_UNIT, rel_tol=2e-2)


def test_equal_pipe_diameters_match_line_sized_result():
    fluid = ctb.ThermState("water", T=363 * u.K, P=680 * u.kPa)
    m_dot = 360 * u.m**3 / u.h * fluid.Dmass
    expected = calculate_Cv(fluid, m_dot, 460 * u.kPa, 150 * u.mm, FL=0.90, Fd=0.46)
    actual = calculate_Cv(
        fluid,
        m_dot,
        460 * u.kPa,
        150 * u.mm,
        FL=0.90,
        Fd=0.46,
        D1=150 * u.mm,
        D2=150 * u.mm,
    )
    _assert_close(actual, expected, rel_tol=1e-12)


def test_solver_uses_downstream_expander_bound():
    d = 100 * u.mm
    sum_zeta, _ = _piping_losses(d, d, 150 * u.mm)
    lower, upper = _Cv_bracket(d, sum_zeta)
    assert lower == 0 * CV_UNIT
    _assert_close(upper, 651.71 * CV_UNIT, rel_tol=1e-5)


def test_solver_rejects_unbracketed_flow():
    _assert_value_error(
        lambda: _solve_Cv(
            lambda Cv: -1 * u.dimensionless,
            100 * u.mm,
            0 * u.dimensionless,
        ),
        "cannot pass the required flow",
    )


def test_pipe_smaller_than_valve_is_not_implemented():
    fluid = ctb.ThermState("water", T=363 * u.K, P=680 * u.kPa)
    m_dot = 360 * u.m**3 / u.h * fluid.Dmass
    _assert_not_implemented(
        lambda: calculate_Cv(
            fluid, m_dot, 460 * u.kPa, 150 * u.mm, FL=0.90, Fd=0.46, D1=100 * u.mm
        )
    )


def test_non_turbulent_flow_is_not_implemented():
    fluid = ctb.ThermState("water", T=363 * u.K, P=680 * u.kPa)
    m_dot = 3.6e-3 * u.m**3 / u.h * fluid.Dmass
    _assert_not_implemented(
        lambda: calculate_Cv(fluid, m_dot, 460 * u.kPa, 150 * u.mm, FL=0.90, Fd=0.46)
    )


def test_two_phase_flow_is_not_implemented():
    fluid = ctb.ThermState("water", T=363 * u.K, Q=0.5)
    m_dot = 1 * u.kg / u.h
    _assert_not_implemented(
        lambda: calculate_Cv(fluid, m_dot, 20 * u.kPa, 150 * u.mm, FL=0.90, Fd=0.46)
    )


def test_high_xT_is_not_implemented():
    fluid = ctb.ThermState("CO2", T=433 * u.K, P=680 * u.kPa)
    fluid_std = ctb.ThermState("CO2", P=101.325 * u.kPa, T=273 * u.K)
    m_dot = 3_800 * u.m**3 / u.h * fluid_std.Dmass
    _assert_not_implemented(
        lambda: calculate_Cv(
            fluid, m_dot, 430 * u.kPa, 100 * u.mm, FL=0.85, Fd=0.42, xT=0.90
        )
    )


def _assert_not_implemented(call):
    try:
        call()
    except NotImplementedError:
        return
    raise AssertionError("Expected NotImplementedError.")


def _assert_value_error(call, message):
    try:
        call()
    except ValueError as error:
        assert message in str(error)
        return
    raise AssertionError("Expected ValueError.")


def _assert_close(actual, expected, *, rel_tol):
    relative_error = abs(actual - expected) / abs(expected)
    units = expected.units
    assert relative_error < rel_tol * u.dimensionless, (
        f"actual: {actual.to(units)}, expected: {expected}, rel_tol: {rel_tol}"
    )


tests = (
    test_example_1_liquid_non_choked,
    test_example_2_liquid_choked,
    test_example_3_gas_non_choked,
    test_example_4_gas_choked,
    test_example_5_liquid_choked_with_fittings,
    test_example_5_piping_factors,
    test_gas_with_attached_fittings,
    test_equal_pipe_diameters_match_line_sized_result,
    test_solver_uses_downstream_expander_bound,
    test_solver_rejects_unbracketed_flow,
    test_pipe_smaller_than_valve_is_not_implemented,
    test_non_turbulent_flow_is_not_implemented,
    test_two_phase_flow_is_not_implemented,
    test_high_xT_is_not_implemented,
)
