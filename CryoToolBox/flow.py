"""Flow-conversion helpers with backward-compatible aliases.

This module is the preferred home for unit-aware flow conversions. Legacy names
from :mod:`functions` remain available as aliases for compatibility.
"""

import logging

from .std_conditions import T_NTP, P_NTP, ureg
from .constants import AIR
from .cp_wrapper import ThermState

logger = logging.getLogger(__name__)


def to_equiv_air(m_dot_fluid, fluid):
    """Convert mass flow into equivalent standard flow of air.

    This is the forward conversion behind the legacy :func:`to_scfma` helper.
    """
    C_fluid = fluid.C_gas_const
    C_air = AIR.C_gas_const

    m_dot_air = m_dot_fluid * C_air / C_fluid * AIR.MZT / fluid.MZT
    q_air = m_dot_air / AIR.Dmass
    q_air.ito(ureg.ft**3 / ureg.min)
    return q_air


def from_equiv_air(q_air, fluid):
    """Convert equivalent standard air flow into fluid mass flow."""
    C_fluid = fluid.C_gas_const
    C_air = AIR.C_gas_const

    m_dot_air = q_air * AIR.Dmass
    m_dot_fluid = m_dot_air * C_fluid / C_air * fluid.MZT / AIR.MZT
    m_dot_fluid.ito(ureg.g / ureg.s)
    return m_dot_fluid


def to_std_flow(flow_rate, fluid):
    """Convert mass flow or actual volumetric flow to standard volumetric flow."""
    fluid_ntp = ThermState(fluid.name)
    fluid_ntp.update('T', T_NTP, 'P', P_NTP)
    if flow_rate.dimensionality == ureg('kg/s').dimensionality:
        q_std = flow_rate / fluid_ntp.Dmass
    elif flow_rate.dimensionality == ureg('m^3/s').dimensionality:
        if fluid.Dmass != -float('Inf') * ureg.kg / ureg.m**3:
            q_std = flow_rate * fluid.Dmass / fluid_ntp.Dmass
        else:
            logger.warning(
                'Flow conditions for volumetric flow %.3s are not set. '
                'Assuming standard flow at NTP.',
                flow_rate,
            )
            q_std = flow_rate
    else:
        raise ValueError(
            'Flow dimensionality is not supported: '
            f'{flow_rate.dimensionality}.'
        )
    q_std.ito(ureg.ft**3 / ureg.min)
    return q_std


def from_std_flow(q_std, fluid):
    """Convert standard volumetric flow to mass flow."""
    fluid_ntp = ThermState(fluid.name)
    fluid_ntp.update('T', T_NTP, 'P', P_NTP)
    m_dot = q_std * fluid_ntp.Dmass
    return m_dot.to(ureg.g / ureg.s)


def propagate_properties(m_dot, fluid_i, pipe, Q_dot=0 * u.W, *, tol=1e-8):
    """Return outlet state for one horizontal constant-area element.

    Solves outlet ``P,Hmass`` using midpoint properties for ``K(Re)`` and
    endpoint specific volumes for acceleration and kinetic-energy change:

    ``P1 - P2 = K_m G**2 (v1 + v2) / 4 + G**2 (v2 - v1)``

    ``h2 - h1 = Q_dot / m_dot - G**2 (v2**2 - v1**2) / 2``
    """

    # 0.40 is the common average-property pressure-drop limit from Rennels.
    # The volume and quality limits are step-size controls for property
    # curvature/two-phase resolution, not hard physical limits.
    max_dP_frac = 0.40
    max_dv_frac = 0.25
    max_dx = 0.05

    if m_dot < 0 * u.kg / u.s:
        raise ctb.piping.HydraulicError("m_dot must be non-negative.")
    if m_dot == 0 * u.kg / u.s:
        if Q_dot != 0 * u.W:
            raise ctb.piping.HydraulicError(
                "Cannot propagate nonzero heat input with m_dot = 0."
            )
        fluid_o = fluid_i.copy()
        fluid_o.update_kw(P=fluid_i.P, Hmass=fluid_i.Hmass)
        return fluid_o

    P1 = fluid_i.P
    h1 = fluid_i.Hmass
    v1 = 1 / fluid_i.Dmass
    G = m_dot / pipe.area
    q = Q_dot / m_dot

    dP_guess = pipe.K(ctb.Re(fluid_i, m_dot, pipe.ID, pipe.area)) * G**2 * v1 / 2
    dP_guess = min(dP_guess, 0.2 * P1)
    h_scale = max(abs(q), abs(G**2 * v1**2 / 2), 1 * u.J / u.kg)

    def state(P, h):
        fluid = fluid_i.copy()
        fluid.update_kw(P=P, Hmass=h)
        return fluid

    def residual(x):
        P2 = x[0] * u.Pa
        h2 = x[1] * u.J / u.kg
        if P2 <= 0 * u.Pa:
            return [1e6, 1e6]

        try:
            fluid_o = state(P2, h2)
            fluid_m = state((P1 + P2) / 2, (h1 + h2) / 2)
            v2 = 1 / fluid_o.Dmass
            K_m = pipe.K(ctb.Re(fluid_m, m_dot, pipe.ID, pipe.area))
            dP_loss = K_m * G**2 * (v1 + v2) / 4
            dP_acc = G**2 * (v2 - v1)
            dke = G**2 * (v2**2 - v1**2) / 2
            return [
                float(((P1 - P2) - dP_loss - dP_acc) / P1),
                float(((h2 - h1) - q + dke) / h_scale),
            ]
        except Exception:
            return [1e6, 1e6]

    solution = root(
        residual, [(P1 - dP_guess).m_as(u.Pa), (h1 + q).m_as(u.J / u.kg)], tol=tol
    )
    err = max(abs(r) for r in residual(solution.x))
    if not solution.success or err > tol:
        raise ctb.piping.HydraulicError(
            f"Outlet-state propagation did not converge: {solution.message!r}."
        )

    fluid_o = state(solution.x[0] * u.Pa, solution.x[1] * u.J / u.kg)
    dP = P1 - fluid_o.P
    dv_frac = abs(float((1 / fluid_o.Dmass - v1) / v1))

    if isinstance(pipe, ctb.piping.Tube):
        if abs(float(dP / P1)) > max_dP_frac:
            raise ctb.piping.HydraulicError(
                "Average-property pressure change is too large; split the element."
            )
        if dv_frac > max_dv_frac:
            raise ctb.piping.HydraulicError(
                "Average-property specific-volume change is too large; split the element."
            )
        if fluid_o.phase != fluid_i.phase:
            raise ctb.piping.HydraulicError(
                f"Outlet state changed phase from {fluid_i.phase} to {fluid_o.phase}; split the element at the boundary."
            )
        if fluid_i.phase == 6 and abs(fluid_o.Q - fluid_i.Q) > max_dx:
            raise ctb.piping.HydraulicError(
                "Two-phase quality change is too large; split the element."
            )

    return fluid_o


def dP_line(m_dot, fluid, line, section, heat_loads):
    """Calculate pressure drop through a cryogenic line."""
    fluid_i = fluid.copy()
    dP = {"total": 0 * u.mbar, "local": 0 * u.mbar}
    res = [fluid.copy()]
    # TODO hardcoded values, no longer applicable and need to be fixed
    if fluid_i.T < 200 * u.K:  # Heat leak only applicable for cold flows
        if fluid_i.name == "helium":
            q_VJ = heat_loads["VJ"]["2K"]
        elif fluid_i.name == "nitrogen":
            q_VJ = heat_loads["VJ"]["50K"]
    else:
        q_VJ = 0 * u.W / u.m
    for el in line:
        if isinstance(el, ctb.piping.Tube):
            A_surf = pi * el.ID * el.L  # TODO add thermal shield area for N2
            Q_dot = q_VJ * A_surf + heat_loads["supports"][section] * el.L
        elif isinstance(el, ctb.piping.Valve):
            D_valve = el.D.m_as(u.inch)
            q_valve = heat_loads["weka"][D_valve]
            Q_dot = q_valve
        else:
            Q_dot = 0 * u.W  # No heat load in other elements
        fluid_o = propagate_properties(m_dot, fluid_i, el, Q_dot)
        res.append(fluid_o.copy())
        dP_i = fluid_i.P - fluid_o.P
        is_local = not isinstance(el, ctb.piping.Tube) or isinstance(
            el, (ctb.piping.Elbow, ctb.piping.Tee)
        )
        if is_local:
            dP["local"] += dP_i
        dP["total"] += dP_i
        fluid_i = fluid_o
    return res, dP


# Compatibility aliases
to_scfma = to_equiv_air
from_scfma = from_equiv_air
to_standard_flow = to_std_flow
to_mass_flow = from_std_flow

__all__ = [
    'from_equiv_air',
    'from_scfma',
    'from_std_flow',
    'to_equiv_air',
    'to_mass_flow',
    'to_scfma',
    'to_standard_flow',
    'to_std_flow',
]
