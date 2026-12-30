"""General engineering helpers spanning thermodynamics and heat transfer.

Historically this module accumulated a broad set of utility functions. It now
contains several distinct domains:

1. flow and relief helper conversions,
2. radiative and conductive heat-transfer utilities,
3. nondimensional transport numbers and natural-convection correlations,
4. material-property fits and stored-energy helpers.

The implementation remains stable for compatibility, but future refactoring
should split these groups into more focused modules.
"""

from math import log, log10, pi
import CoolProp.CoolProp as CP
from .std_conditions import ureg, Q_, P_NTP
from .constants import AIR
from .cp_wrapper import ThermState
from . import cga
from . import logger
from .flow import (
    from_equiv_air,
    from_scfma,
    from_std_flow,
    to_equiv_air,
    to_mass_flow,
    to_scfma,
    to_standard_flow,
    to_std_flow,
)
from .relief import A_relief_API, PRV_flow, m_max
from scipy.interpolate import interp1d
from scipy.integrate import quad
from enum import Enum

# TNT equivalent Energy of Explosion (ASME PCC-2)
E_TNT = 4266920 * ureg.J / ureg.kg
R_scaled = [20, 12, 6, 2] * ureg.m/ureg.kg**(1/3)

sigma = ureg.stefan_boltzmann_constant
# Basic thermodynamic functions


class NISTError(ValueError):
    """Raised when a requested NIST material property cannot be evaluated."""

    def __init__(self, message):
        self.message = message
        super().__init__(message)


def Cv_to_Kv(Cv):
    """
    Convert flow coefficient from US units (Cv) to metric units (Kv).

    Parameters
    ----------
    Cv : flow coefficient (dimensionless, implied units: gal/(min*psi^0.5))

    Returns
    -------
    flow coefficient (dimensionless, implied units: m^3/(h*bar^0.5))
    """
    Cv *= ureg.gal/(ureg.min*ureg.psi**0.5)
    return Cv.m_as(ureg.m**3/(ureg.h*ureg.bar**0.5))


def Kv_to_Cv(Kv):
    """
    Convert flow coefficient from metric units (Kv) to US units (Cv).

    Parameters
    ----------
    Kv : flow coefficient (dimensionless, implied units: m^3/(h*bar^0.5))

    Returns
    -------
    flow coefficient (dimensionless, implied units: gal/(min*psi^0.5))
    """
    Kv *= ureg.m**3/(ureg.h*ureg.bar**0.5)
    return Kv.m_as(ureg.gal/(ureg.min*ureg.psi**0.5))


def theta_heat(fluid, step=0.01):
    """Deprecated compatibility wrapper for :func:`CryoToolBox.cga.theta`.

    Parameters
    ----------
    fluid : ThermState
        Fluid state used for the CGA temperature calculation.
    step : float, optional
        Deprecated legacy argument retained for compatibility.
    """
    logger.warning('Deprecated. Use ht.cga.theta() instead.')
    return cga.theta(fluid, step)


def rad_hl(T_1, eps_1, T_2, eps_2, F1_2=1, baffles={'N': 0, 'eps': 0.02}):
    """
    Calculate radiative heat load including reduction due to baffles.
    Based on Kaganer "Thermal insulation in cryogenic engineering", p. 42.

    Parameters
    ----------
    eps_1 : float
        emissivity of the first surface
    eps_2 : float
        emissivity of the second surface
    T_1 : Quantity {temperature: 1}
        temperature of the first surface
    T_2 : Quantity {temperature: 1}
        temperature of the second surface
    F1_2 : float
        F1_2 = F_cold/F_hot
    baffles : dict
        N - number of baffles
        eps - emissivity of the baffle, assumed to be same on both sides

    Returns
    -------
    dict
            :q0: heat load without any baffles
            q_baffle : heat load with the baffles
            eta : effectiveness of the baffles
    """
    # TODO This function will be refactored
    N_baffles = baffles['N']
    eps_baffle = baffles['eps']

    eps_mut = 1/(1/eps_1 + F1_2*(1/eps_2-1))  # Mutual emissivity
    T_1.ito(ureg.K)
    T_2.ito(ureg.K)
    q0 = eps_mut*sigma*(T_2**4 - T_1**4)*F1_2
    eps_baffle_mut = eps_baffle/(2-eps_baffle)
    eta = (1+N_baffles*eps_mut/eps_baffle_mut)**(-1)
    q_baffle = eta*q0
    return q_baffle.to(ureg.W/ureg.m**2)


def conduction_1D(A_cross, L, k, dT):
    """Calculate 1-dimensional heat flow rate.

    Parameters
    ----------
    A_cross : Quantity {length: 2}
        cross-sectional area
    L : Quantity {length: 1}
        length
    k : Quantity {length: 1, mass: 1, temperature: -1, time: -3}
        material thermal conductivity
    dT : Quantity {temperature: 1}
        temperature difference

    Returns
    -------
    Quantity {length: 2, mass: 1, time: -3}
        heat flow rate
    """

    q = k * A_cross / L * dT
    return q.to(ureg.W)


def conduction_cyl(D_i, D_o, L, k, dT):
    """Calculate heat flow through cylindrical wall

    Parameters
    ----------
    D_i : Quantity {length: 2}
        inner diameter
    D_o : Quantity {length: 2}
        outer diameter
    L : Quantity {length: 1}
        length
    k : Quantity {length: 1, mass: 1, temperature: -1, time: -3}
        material thermal conductivity
    dT : Quantity {temperature: 1}
        temperature difference, T_i - T_o

    Returns
    -------
    Quantity {length: 2, mass: 1, time: -3}
        heat flow rate
    """
    q = 2 * pi * L * k * dT / log(D_o/D_i)
    return q.to(ureg.W)


def Re(fluid, m_dot, D_H, A_cross):
    """
    Calculate Reynolds number.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)
    m_dot : mass flow
    D_H : hydraulic diameter of a pipe
    A_cross : cross-sectional area of a pipe

    Returns
    -------
    Reynolds number, dimensionless
    """
    rho = fluid.Dmass
    v = m_dot / (rho*A_cross)
    mu = fluid.viscosity
    Re_ = v * D_H * rho / mu
    return float(Re_)


def two_phase_viscosity(fluid, model='cicchitti'):
    """
    Calculate viscosity of a liquid-vapor mixture for friction in pipes.

    A mixture has no viscosity of its own. Each model is a convention for the
    Reynolds number of two-phase flow that is treated as a single fluid with
    the density of the mixture, `fluid.Dmass`. The result is not suitable for
    heat transfer. Other functions, e.g., `Re`, `dP_incomp` and `dP_isot`, do
    not use it.

    Parameters
    ----------
    fluid : ThermState object describing two-phase state, 0 <= Q <= 1
    model : 'cicchitti' (default), 'mcadams' or 'dukler'

    Returns
    -------
    Quantity {length: -1, mass: 1, time: -1}
        mixture viscosity

    Raises
    ------
    ValueError
        if the state is not two-phase or the model is unknown

    Notes
    -----
    x is the mass fraction of vapor, beta its volume fraction without slip, l
    is saturated liquid and g is saturated vapor:

    - cicchitti: mu = x*mu_g + (1-x)*mu_l
    - mcadams: 1/mu = x/mu_g + (1-x)/mu_l
    - dukler: mu = beta*mu_g + (1-beta)*mu_l

    Expect about 30 % uncertainty in the pressure drop with any model. It can
    also be much too low: single measured values were about three times the
    calculated ones for hydrogen, and up to six times for nitrogen with less
    than 15 % vapor.

    For helium the models give nearly the same friction. For nitrogen and
    argon cicchitti gives more than mcadams, typically about 5 % in commercial
    steel pipe and 25 % in smooth tubes; dukler gives about 1 % and 12 % less
    than mcadams. None of the models covers stratified flow, which can occur
    in horizontal pipes at low velocity.

    Examples
    --------
    >>> import CryoToolBox as ctb
    >>> fluid = ctb.ThermState('helium', P=1.2*ctb.ureg.bar, Q=0.3)
    >>> print(ctb.two_phase_viscosity(fluid).to('uPa*s').round(2))
    2.54 micropascal * second
    """
    if model not in ('cicchitti', 'mcadams', 'dukler'):
        raise ValueError(
            f"Unknown two-phase viscosity model {model!r}. "
            "Use 'cicchitti', 'mcadams' or 'dukler'.")
    Q = fluid.Q
    # Rounding can put a saturated state slightly outside of 0 <= Q <= 1.
    if not -1e-9 < Q < 1 + 1e-9:
        raise ValueError(
            f'The state is not two-phase (Q = {Q}). '
            'Use fluid.viscosity for a single phase.')
    if not 0 < Q < 1:
        # REFPROP has no saturated outputs outside of the range, and HEPROP can
        # report 0 or 1 for a single phase.
        return fluid.viscosity

    x = fluid.Qmass
    liquid = fluid._AbstractState.saturated_liquid_keyed_output
    vapor = fluid._AbstractState.saturated_vapor_keyed_output
    mu_l, mu_g = liquid(CP.iviscosity), vapor(CP.iviscosity)
    if model == 'cicchitti':
        mu = x*mu_g + (1-x)*mu_l
    elif model == 'mcadams':
        mu = 1 / (x/mu_g + (1-x)/mu_l)
    else:
        V_l, V_g = (1-x)/liquid(CP.iDmass), x/vapor(CP.iDmass)
        mu = (V_g*mu_g + V_l*mu_l) / (V_g+V_l)
    return mu * ureg.Pa * ureg.s


def Pr(fluid):
    """
    Calculate Prandtl number.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)

    Returns
    -------
    Prandtl number, dimensionless
    """
    return fluid.Prandtl


def Gr(fluid, T_surf, L_surf):
    """
    Calculate Grashof number.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)
    T_surf : surface temperature
    L_surf : characteristic length

    Returns
    -------
    Grashof number, dimensionless
    """
    nu_fluid = fluid.viscosity/fluid.Dmass  # kinematic viscosity
    beta_exp = fluid.isobaric_expansion_coefficient
    Gr_ = ureg.g_0 * L_surf**3 * beta_exp * abs(T_surf-fluid.T) / nu_fluid**2
    return float(Gr_)


def Ra(fluid, T_surf, L_surf):
    """
    Calculate Rayleigh number.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)
    T_surf : surface temperature
    L_surf : characteristic length

    Returns
    -------
    Rayleigh number, dimensionless
    """
    return Gr(fluid, T_surf, L_surf)*fluid.Prandtl


def mean_free_path(fluid):
    """
    Calculate mean free path.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)

    Returns
    -------
    mean free path, dimensionless.
    """
    mu = fluid.viscosity
    P = fluid.P
    Ru = ureg.molar_gas_constant
    T = fluid.T
    M = fluid.molar_mass
    return mu/P*(pi*Ru*T/(2*M))**0.5


def Kn(fluid, L):
    """
    Calculate Knudsen number.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)
    L : characteristic length

    Returns
    -------
    Knudsen number, dimensionless

    Notes
    -----
    The Knudsen number can be used to determine the flow regime:
    $Kn < 0.01$: Continuum flow
    $0.01 < Kn < 0.1$: Slip flow
    $0.1 < Kn < 10$: Transitional flow
    $Kn > 10$: Free molecular flow
    """
    lambda_ = mean_free_path(fluid)
    return lambda_/L



def Nu_blend(Nu_lam, Nu_turb, m):
    """Calculate Nu number using blending equation of Churchill and Usagi.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.32).
    """
    return (Nu_lam**m + Nu_turb**m)**(1/m)


def C_t_V(Pr_):
    """Calculate turbulent coefficient C_t for vertical wall.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.24).
    """
    return (0.13*Pr_**0.22)/(1+0.61*Pr_**0.81)**0.42


def C_l(Pr_):
    """Calculate thin-layer coefficient C_l.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.13).
    """
    return 0.671/(1+(0.492/Pr_)**(9/16))**(4/9)


def Nu_T_vplate(Pr_, Ra_):
    """Calculate thin-layer Nu number for a vertical isothermal plate.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.33a).
    """
    return C_l(Pr_) * Ra_**0.25


def Nu_l_vplate(Pr_, Ra_):
    """Calculate laminar Nu number for a vertical isothermal plate.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.33b).
    """
    return 2 / log(1+2/Nu_T_vplate(Pr_, Ra_))


def Nu_t_vplate(Pr_, Ra_):
    """Calculate turbulent Nu number for a vertical isothermal plate.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.33c).
    """
    return C_t_V(Pr_) * Ra_**(1/3) / (1+1.4e9*Pr_/Ra_)


def Nu_vplate(Pr_, Ra_):
    """Calculate Nusselt number for a vertical isothermal plate.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.33d).
    """
    Nu_lam = Nu_l_vplate(Pr_, Ra_)
    Nu_turb = Nu_t_vplate(Pr_, Ra_)
    return Nu_blend(Nu_lam, Nu_turb, m=6)


def Nu_T_hcyl(Pr_, Ra_):
    """Calculate thin-layer Nusselt number for isothermal horizontal cylinder.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.45a).
    """
    return 0.772 * Nu_T_vplate(Pr_, Ra_)


def Nu_l_hcyl(Pr_, Ra_):
    """Calculate laminar Nusselt number for isothermal horizontal cylinder.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.45b).
    """
    if Ra_ >= 1e-4:
        f = 0.8
    else:
        f = 1 - 0.13/Nu_T_hcyl(Pr_, Ra_)**0.16
    return 2*f / log(1+2*f/Nu_T_hcyl(Pr_, Ra_))


def Nu_t_hcyl(Ra_, C_t_bar):
    """Calculate turbulent Nusselt number for isothermal horizontal cylinder.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.45c).
    """
    return C_t_bar * Ra_**(1/3)


def C_t_bar_cyl(Pr_):
    """Interpolate value of the turbulent coefficient C_t for isothermal
    horizontal cylinder (C/L=1).
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) Table 4.2.
    """
    # Using 0.71 value for 0.7..0.71 Pr rang
    Pr_values = (0.7, 0.71, 6.0, 100, 2000)
    C_t_bar_values = (0.103, 0.103, 0.109, 0.097, 0.088)
    C_t_bar_interp = interp1d(Pr_values, C_t_bar_values)
    return C_t_bar_interp(Pr_)


def Nu_hcyl(Pr_, Ra_):
    """Calculate Nusselt number for isothermal horizontal cylinder.
    Only natural convection currently supported.
    Based on Handbook of heat transfer by Rohsenow, Hartnet,
    Cho (HHT) (4.45d)

    Parameters
    ----------

    Returns
    -------
    Nusselt number, dimensionless
    """
    Nu_l = Nu_l_hcyl(Pr_, Ra_)
    C_t_bar = C_t_bar_cyl(Pr_)
    Nu_t = Nu_t_hcyl(Ra_, C_t_bar)
    Nu_ = Nu_blend(Nu_l, Nu_t, m=10)
    return float(Nu_)


def Nu_l_vcyl(Pr_, Ra_, D_cyl, L_cyl):
    """Calculate laminar Nusselt number for vertical cylinder.
    From Handbook of heat transfer by Rohsenow, Hartnet, Cho (HHT) (4.44).
    """
    zeta = 1.8 * L_cyl/D_cyl / Nu_T_vplate(Pr_, Ra_)
    return zeta / log(1+zeta) * Nu_l_vplate(Pr_, Ra_)


def Nu_vcyl(Pr_, Ra_, D_cyl, L_cyl):
    """ Calculate Nusselt number for vertical isothermal cylinder.
    Only natural convection currently supported.
    Based on Handbook of heat transfer by Rohsenow, Hartnet,
    Cho (HHT).

    Parameters
    ----------
    Pr_ : Prandtl number
    Ra_ : Rayleigh number
    D_cyl : cylinder diameter
    L_cyl : cylinder length

    Returns
    -------
    Nusselt number, dimensionless
    """
    Nu_l = Nu_l_vcyl(Pr_, Ra_, D_cyl, L_cyl)
    Nu_t = Nu_t_vplate(Pr_, Ra_)
    Nu_ = Nu_blend(Nu_l, Nu_t, m=6)
    return float(Nu_)


def heat_trans_coef(fluid, Nu, L_surf):
    """
    Calculate heat transfer coefficient.

    Parameters
    ----------
    fluid : ThermState object describing thermodynamic state (fluid, T, P)
    Nu : Nusselt number
    L_surf : characteristic length:
        :Horizontal cylinder: L_surf = D_cyl
        :Vertical cylinder: L_surf = L_cyl

    Returns
    -------
    heat transfer coefficient
    """
    h = fluid.conductivity * Nu / L_surf
    return h.to(ureg.W/(ureg.m**2*ureg.K))


def Bi(k, L_c, h):
    """
    Calculate Biot number for a solid.

    Parameters
    ----------
    k : thermal conductivity of the solid
    L_c : characteristic length; L_c = V/A_s, where
        V : volume of the solid
        A_s : surface area of the solid
    h : heat transfer coefficient

    Returns
    -------
    Biot number, dimensionless
    """
    Bi_ = h * L_c / k
    return Bi_.to_base_units()


_zeta1_cyl_data = [0.1412, 0.1995, 0.2440, 0.2814, 0.3143, 0.3438, 0.3709,
                   0.3960, 0.4195, 0.4417, 0.5376, 0.6170, 0.6856, 0.7456,
                   0.8516, 0.9408, 1.0184, 1.0873, 1.1490, 1.2048, 1.2558,
                   1.5994, 1.7887, 1.9081, 1.9898, 2.0490, 2.0937, 2.1286,
                   2.1566, 2.1795, 2.2881, 2.3261, 2.3455, 2.3572, 2.3809]
# Table 5.1, Fundamentals of Heat and Mass Transfer, F. Incropera, 2006.


_C1_cyl_data = [1.0025, 1.0050, 1.0075, 1.0099, 1.0124, 1.0148, 1.0173, 1.0197,
                1.0222, 1.0246, 1.0365, 1.0483, 1.0598, 1.0712, 1.0932, 1.1143,
                1.1345, 1.1539, 1.1724, 1.1902, 1.2071, 1.3384, 1.4191, 1.4698,
                1.5029, 1.5253, 1.5411, 1.5526, 1.5611, 1.5677, 1.5919, 1.5973,
                1.5993, 1.6002, 1.6015]
# Table 5.1, Fundamentals of Heat and Mass Transfer, F. Incropera, 2006.


_Bi_data = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10,
            0.15, 0.20, 0.25, 0.30, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 2, 3,
            4, 5, 6, 7, 8, 9, 10, 20, 30, 40, 50, 100]

_C1_cyl_fin = interp1d(_Bi_data, _C1_cyl_data)
# Linear interpolation for finite Biot numbers

_zeta1_cyl_fin = interp1d(_Bi_data, _zeta1_cyl_data)
# Linear interpolation for finite Biot numbers


def C1_cyl(Bi_):
    """
    Calculate first term C1 coefficient for infinite cylinder.

    Parameters
    ----------
    Bi_ : Biot number

    Returns
    -------
    C1 for infinite cylinder
    """
    if Bi_ > 100:
        C1 = 1.6018
        # Table 5.1, Fundamentals of Heat and Mass Transfer,
        # F. Incropera, 2006.
    else:
        C1 = _C1_cyl_fin(Bi_)
    return C1


def zeta1_cyl(Bi_):
    """
    Calculate first term zeta1 coefficient for infinite cylinder.

    Parameters
    ----------
    Bi_ : Biot number

    Returns
    -------
    zeta1 for infinite cylinder
    """
    if Bi_ > 100:
        zeta1 = 2.4050
        # Table 5.1, Fundamentals of Heat and Mass Transfer,
        # F. Incropera, 2006.
    else:
        zeta1 = _zeta1_cyl_fin(Bi_)
    return zeta1


def Fo_cyl(theta, Bi_):
    """
    Calculate Fourier number for infinite cylinder using approximate solution.
    Approximate solution is applicable when the solid has uniform temperature.

    Parameters
    ----------
    theta : dimensionless temperature difference
    Bi_ : Biot number

    Returns
    -------
    Fourier number, dimensionless
    """
    zeta1 = zeta1_cyl(Bi_)
    C1 = C1_cyl(Bi_)
    Fo_ = -1 / zeta1**2 * log(theta/C1)
    return Q_(Fo_, ureg.dimensionless)


def alpha(k, rho, C):
    """
    Calculate thermal diffusivity.

    Parameters
    ----------
    k : thermal conductivity of the solid
    rho : density of the solid
    C : specific heat capacity

    Returns
    -------
    thermal diffusivity
    """
    alpha_ = k / (rho*C)
    return alpha_.to(ureg.m**2/ureg.s)


def theta_temp(T, T_i, T_inf):
    """
    Calculate dimensionless temperature difference. Used for transient
    conduction and convection.

    Parameters
    ----------
    T : variable temperature of the solid
    T_i : initially uniform temperature of the solid
    T_inf : temperature of the medium

    Returns
    -------
    temperature difference, dimensionless
    """
    theta_temp_ = (T-T_inf) / (T_i-T_inf)
    return theta_temp_.to_base_units()


def _nist_log_fit(T, coefs):
    """
    Calculate NIST curve fit for given coefficients.
    https://trc.nist.gov/cryogenics/materials/materialproperties.htm

    Parameters
    ----------
    T : temperature, K
    coefs : coefficients from NIST cryo properties database

    Returns
    -------
    thermal property (e.g. thermal conductivity)
    """
    y = 0
    for ind, coef in enumerate(coefs):
        y += coef*log10(T)**ind
    return 10**y


def _nist_pow_fit(T, coefs):
    """
    Calculate NIST curve fit for given coefficients.
    https://trc.nist.gov/cryogenics/materials/materialproperties.htm

    Parameters
    ----------
    T : temperature, K
    coefs : coefficients from NIST cryo properties database

    Returns
    -------
    thermal property (e.g. linear expansion)
    """
    y = 0
    for ind, coef in enumerate(coefs):
        y += coef*T**ind
    return y


def _nist_Cu_log_fit(T, coefs):
    """
    Calculate NIST curve fit for copper thermal conductivity for
    given coefficients.
    https://trc.nist.gov/cryogenics/materials/materialproperties.htm

    Parameters
    ----------
    T : temperature, K
    coefs : coefficients from NIST cryo properties database

    Returns
    -------
    thermal property (e.g. thermal conductivity)
    """
    a, b, c, d, e, f, g, h, i = coefs
    y = (a + c*T**0.5 + e*T + g*T**1.5 + i*T**2) / \
        (1 + b*T**0.5 + d*T + f*T**1.5 + h*T**2)
    return 10**y


def _nist_fits(data, coefs=None):
    """Return temperature-ordered fit definitions for a property."""
    fits = data.get('fits')
    if fits is None:
        fits = ({'range': data['range'],
                 'coefs': data['coefs'] if coefs is None else coefs},)
    return tuple(sorted(fits, key=lambda fit: fit['range'][0]))


def _nist_fit_at(T, fits):
    """Return the fit covering ``T``, preferring the upper fit at a boundary."""
    matches = [fit for fit in fits
               if fit['range'][0] <= T <= fit['range'][1]]
    if matches:
        return matches[-1]

    ranges = ', '.join(f'{low}-{high} K'
                       for low, high in (fit['range'] for fit in fits))
    raise NISTError(f'Temperature is out of bounds: {T} K; '
                    f'valid equation range(s): {ranges}.')


def _nist_value(T, data, fits):
    """Evaluate one property value after validating the equation range."""
    fit = _nist_fit_at(T, fits)
    if T < data.get('Tlow', 0):
        return data['f']
    return fit.get('fun', data['fun'])(T, fit['coefs'])


def _nist_quad(T1, T2, fun, fits):
    """
    Calculate average value of the property for given temperature range.
    https://trc.nist.gov/cryogenics/materials/materialproperties.htm

    Parameters
    ----------
    T1, T2 : float
        Temperature bounds in K.
    fun : callable
        Default curve-fit function.
    fits : sequence of mappings
        Coefficients and equation range for each fit.

    Returns
    -------
    thermal property (e.g. thermal conductivity)
    """
    low, high = sorted((T1, T2))
    integral = 0
    cursor = low
    for fit in fits:
        fit_low, fit_high = fit['range']
        start = max(low, fit_low, cursor)
        stop = min(high, fit_high)
        if start >= stop:
            continue
        if start > cursor:
            raise NISTError(f'No NIST equation covers {cursor}-{start} K.')
        fit_fun = fit.get('fun', fun)
        integral += quad(fit_fun, start, stop,
                         args=(fit['coefs'],))[0]
        cursor = stop
    if cursor < high:
        raise NISTError(f'No NIST equation covers {cursor}-{high} K.')
    return integral / (high-low)


def nist_property(material, prop, T1, T2=None, RRR_OFHC=None):
    """
    Calculate a solid-material property using the NIST cryogenic database.
    https://trc.nist.gov/cryogenics/materials/materialproperties.htm

    Parameters
    ----------
    material : Material or str
        Material identifier.
    prop : Property or str
        Property identifier.
    T1 : Quantity
        Temperature, or first bound for an average/difference calculation.
    T2 : Quantity, optional
        Second temperature bound. For linear expansion, the result is the
        change from ``T1`` to ``T2``. Other properties return their average
        over the interval.
    RRR_OFHC : int, optional
        Residual-resistivity ratio for OFHC copper thermal conductivity.

    Returns
    -------
    Quantity
        Requested property value, interval average, or expansion difference.
    """
    try:
        data = _NIST_DATA[material][prop]
    except (KeyError, TypeError) as exc:
        raise NISTError(f'No NIST data for material {material!r} and '
                        f'property {prop!r}.') from exc

    if material == Material.OFHC and prop == Property.TC:
        if RRR_OFHC is None:
            logger.warning('RRR for OFHC is not defined. Using RRR=100.')
            RRR_OFHC = 100
        try:
            coefs = data['coefs'+str(RRR_OFHC)]
        except KeyError as exc:
            raise NISTError(f'No data for RRR {RRR_OFHC}. '
                            'Use RRR 50, 100, 150, 300 or 500') from exc
    else:
        coefs = data.get('coefs')
    fits = _nist_fits(data, coefs)
    fun = data['fun']
    unit = data['unit']

    T1 = T1.m_as(ureg.K)
    value_1 = _nist_value(T1, data, fits)
    if T2 is None:
        return value_1 * unit

    T2 = T2.m_as(ureg.K)
    value_2 = _nist_value(T2, data, fits)
    if prop == Property.LE:
        value = value_2 - value_1
    elif T1 == T2:
        value = value_1
    else:
        value = _nist_quad(T1, T2, fun, fits)
    return value * unit


class Material(str, Enum):
    """Available materials with low temperature with fits NIST."""
    SS304 = 'SS304'  # AISI 304 Stainless Steel
    SS316 = 'SS316'  # AISI 316 Stainless Steel
    AL6061 = 'AL6061'  # 6061-T6 Aluminum (UNS A96061)
    G10 = 'G10'  # G10
    PTFE = 'PTFE'  # PTFE/Teflon
    OFHC = 'OFHC'  # Oxygen-free High thermal conductivity copper


class Property(str, Enum):
    """Available low temperature properties from NIST."""
    TC = 'TC'  # TC - thermal conductivity, W/(m*K)
    SH = 'SH'  # SH - specific heat, J/(kg*K)
    EC = 'EC'  # EC - expansion coefficient, 1/K
    LE = 'LE'  # LE - linear expansion, dimensionless


_NIST_DATA = {
    Material.SS304:
    {
        Property.TC: {'coefs': [-1.4087, 1.3982, 0.2543, -0.6260, 0.2334,
                                0.4256, -0.4658, 0.1650, -0.0199],
                      'range': (1, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.LE: {'coefs': [-2.9554E2, -3.9811E-1, 9.2683E-3,
                                -2.0261E-5, 1.7127E-8],
                      'range': (4, 300),
                      'fun': _nist_pow_fit,
                      'Tlow': 23,
                      'f': -300.04,
                      'unit': 1e-5*ureg.m/ureg.m},
        Property.SH: {'coefs': [22.0061, -127.5528, 303.647, -381.0098,
                                274.0328, -112.9212, 24.7593, -2.239153, 0],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)},
    },
    Material.SS316:
    {
        Property.TC: {'coefs': [-1.4087, 1.3982, 0.2543, -0.6260, 0.2334,
                                0.4256, -0.4658, 0.1650, -0.0199],
                      'range': (1, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.SH: {'fits': (
                          {'coefs': [12.2486, -80.6422, 218.743, -308.854,
                                     239.5296, -89.9982, 3.15315, 8.44996,
                                     -1.91368],
                           'range': (4, 50)},
                          {'coefs': [-1879.464, 3643.198, 76.70125, -6176.028,
                                     7437.6247, -4305.7217, 1382.4627,
                                     -237.22704, 17.05262],
                           'range': (50, 300)},
                      ),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)},
    },
    Material.AL6061:
    {
        Property.TC: {'coefs': [0.07918, 1.0957, -0.07277, 0.08084, 0.02803,
                                -0.09464, 0.04179, -0.00571, 0],
                      'range': (1, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.SH: {'coefs': [46.6467, -314.292, 866.662, -1298.3, 1162.27,
                                -637.795, 210.351, -38.3094, 2.96344],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)},
        Property.LE: {'coefs': [-4.1277E2, -3.0389E-1, 8.7696E-3,
                                -9.9821E-6, 0],
                      'range': (4, 300),
                      'fun': _nist_pow_fit,
                      'Tlow': 18,
                      'f': -415.45,
                      'unit': 1e-5*ureg.m/ureg.m},
    },
    Material.G10:
    {
        Property.TC: {'coefs': [-4.1236, 13.788, -26.068, 26.272, -14.663,
                                4.4954, -0.6905, 0.0397, 0],
                      'range': (10, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.SH: {'coefs': [-2.4083, 7.6006, -8.2982, 7.3301, -4.2386,
                                1.4294, -0.24396, 0.015236, 0],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)}
    },
    Material.PTFE:
    {
        Property.TC: {'coefs': [2.7380, -30.677, 89.430, -136.99, 124.69,
                                -69.556, 23.320, -4.3135, 0.33829],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.SH: {'coefs': [31.88256, -166.51949, 352.01879, -393.44232,
                                259.98072, -104.61429, 24.99276, -3.20792,
                                0.16503],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)},
        Property.LE: {'coefs': [-2.125E3, -8.201E-1, 6.161E-2,
                                -3.171E-4, 6.850E-7],
                      'range': (4, 300),
                      'fun': _nist_pow_fit,
                      'Tlow': 0,  # NA
                      'f': None,  # NA
                      'unit': 1e-5*ureg.m/ureg.m},
    },
    Material.OFHC:
    {
        Property.EC: {'coefs': [-17.9081289, 67.131914, -118.809316,
                                109.9845997, -53.8696089, 13.30247491,
                                -1.30843441],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': 1e-6/ureg.K},
        Property.TC: {'coefs50': [1.8743, -0.41538, -0.6018, 0.13294,
                                  0.26426, -0.0219, -0.051276, 0.0014871,
                                  0.003723],
                      'coefs100': [2.2154, -0.47461, -0.88068, 0.13871,
                                   0.29505, -0.02043, -0.04831, 0.001281,
                                   0.003207],
                      'coefs150': [2.3797, -0.4918, -0.98615, 0.13942,
                                   0.30475, -0.019713, -0.046897, 0.0011969,
                                   0.0029988],
                      'coefs300': [1.357, 0.3981, 2.669, -0.1346, -0.6683,
                                   0.01342, 0.05773, 0.0002147, 0],
                      'coefs500': [2.8075, -0.54074, -1.2777, 0.15362,
                                   0.36444, -0.02105, -0.051727, 0.0012226,
                                   0.0030964],
                      'range': (4, 300),
                      'fun': _nist_Cu_log_fit,
                      'unit': ureg.W/(ureg.m*ureg.K)},
        Property.SH: {'coefs': [-1.91844, -0.15973, 8.61013, -18.996,
                                21.9661, -12.7328, 3.54322, -0.3797, 0,
                                ],
                      'range': (4, 300),
                      'fun': _nist_log_fit,
                      'unit': ureg.J/(ureg.kg*ureg.K)},
    },
}


def stored_energy(fluid, volume):
    """Calculate stored energy in volume using Baker equation."""
    P = fluid.P
    V = volume
    k = fluid.gamma
    E_stored = P * V / (k-1) * (1-(P_NTP/P)**((k-1)/k))
    return E_stored.to(ureg.lbf*ureg.ft)


def blast_radius(E_stored):
    """Calculate maximum distance for debris, eardrum rupture,
    lung damage, and fatality based on ASME PCC-2."""
    W_TNT = E_stored / E_TNT  # Energy equivalent in TNT
    D_1 = z_1 * W_TNT.m_as(ureg.kg)**(1/3)  # noqa: F821 (REL-4)
    D_2 = z_2 * W_TNT.m_as(ureg.kg)**(1/3)  # noqa: F821 (REL-4)
    D_3 = z_3 * W_TNT.m_as(ureg.kg)**(1/3)  # noqa: F821 (REL-4)
    return (D_1, D_2, D_3)
