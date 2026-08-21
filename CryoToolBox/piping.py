"""Piping elements, lookup tables, and hydraulic calculations.

The main source for many of the loss correlations is Crane TP-410, with
additional geometry and design helpers included for practical cryogenic piping
workflows. This module currently spans several concerns and is a primary
candidate for future refactoring into a dedicated subpackage.
"""
from math import pi, sin, log, log10, sqrt, tan, isfinite
from importlib.resources import files
from . import logger
from .std_conditions import ureg, Q_, P_NTP
from .functions import AIR
from .functions import stored_energy
from .functions import Re
from .relief import G_nozzle, equivalent_orifice
from .geometry import circle_area
import pint
import yaml
from scipy.optimize import root_scalar
from collections.abc import MutableSequence
from collections import namedtuple
from abc import ABC, abstractmethod
from scipy.integrate import quad
from dataclasses import dataclass
import re

pint.set_application_registry(ureg)


class PipingError(Exception):
    """Base exception for piping lookup and element definition errors."""

    def __init__(self, message):
        self.message = message
        super().__init__(message)


class HydraulicError(Exception):
    """Base exception for hydraulic calculations and invalid flow states."""

    def __init__(self, message):
        self.message = message
        super().__init__(message)


class ChokedFlow(HydraulicError):
    """Raised when a calculation reaches a choked-flow limit."""

    def __init__(self, message):
        self.message = message
        super().__init__(message)


def _load_table(table_name):
    """Load a dimensional lookup table from package data.

    The YAML files store nominal dimensions in inches without units. This
    loader attaches units and validates a few schema expectations so table
    regressions are caught close to import time.
    """
    with files(__package__).joinpath(table_name).open(encoding='utf-8') as fh:
        yaml_table = yaml.safe_load(fh)
    result = {}
    for D, sub_table in yaml_table.items():
        result.update({D: {k: v * ureg.inch for k, v in sub_table.items()}})
    _validate_table(table_name, result)
    return result


def _validate_table(table_name, table):
    """Validate the basic structure and values of a dimensional lookup table."""
    if not table:
        raise PipingError(f'{table_name} is empty.')

    metadata_keys = {'OD'}
    if table_name == 'NPS_table.yaml':
        metadata_keys.add('DN')

    for nominal_size, row in table.items():
        if 'OD' not in row:
            raise PipingError(
                f'{table_name} entry {nominal_size!r} is missing required key '
                "'OD'."
            )

        od = row['OD']
        if od <= 0 * ureg.inch:
            raise PipingError(
                f'{table_name} entry {nominal_size!r} has non-positive OD {od}.'
            )

        thickness_keys = [key for key in row if key not in metadata_keys]
        if not thickness_keys:
            raise PipingError(
                f'{table_name} entry {nominal_size!r} has no wall-thickness '
                'data.'
            )

        for key, value in row.items():
            if value <= 0 * ureg.inch:
                raise PipingError(
                    f'{table_name} entry {nominal_size!r} field {key!r} has '
                    f'non-positive value {value}.'
                )
            if key in thickness_keys and 2 * value >= od:
                raise PipingError(
                    f'{table_name} entry {nominal_size!r} field {key!r} has '
                    f'wall {value} inconsistent with OD {od}.'
                )


NPS_table = _load_table('NPS_table.yaml')
COPPER_TABLE = _load_table('copper_table.yaml')

NPS_PATTERN = re.compile(
    r'(?:nps)?\s*'
    r'(?!0+\.?0*(?:[^\d.]|$))(\d+\.?\d*)'
    r'\s*(?:in(?:ch)?)?\s*(?:nps)?\s*'
    r'sch\s*(\d+)(?:nps)?$',
    re.IGNORECASE,
)
TUBE_PATTERN = re.compile(
    r'^(\d*\.?\d*\s*(?:"|in(?:ch)?|[cmu]m))\s*x\s*'
    r'(\d*\.?\d*\s*(?:"|in(?:ch)?|[cmu]m))$',
    re.IGNORECASE,
)

ReinforcementAreaResult = namedtuple('ReinforcementAreaResult',
                                     ['A1', 'A2', 'A3', 'A4', 'd2', 'safe'])


class PipingElement(ABC):
    """Generic piping element."""

    @property
    @abstractmethod
    def area(self):
        """Flow area used as the reference area for the element."""
        pass

    @abstractmethod
    def K(Re):
        """Return the dimensionless loss coefficient for the element."""
        pass

    @abstractmethod
    def __str__(self):
        pass


class Tube(PipingElement):
    """
    Tube, requires OD and wall thickness specified
    """

    def __init__(self,
                 OD,
                 wall=0 * ureg.m,
                 L=0 * ureg.m,
                 c=0 * ureg.m,
                 wall_tol=None,
                 eps=0.0018 * ureg.inch):
        """Generate tube object.

        Parameters
        ----------
        OD : ureg.Quantity {length: 1}
            Outer diameter of the tube.
        wall : ureg.Quantity {length: 1}
            Wall thickness of the tube.
        T : ureg.Quantity {length: 1}
            Minimum wall thickness considering manufacturer's minus tolerance.
        L : ureg.Quantity {length: 1}
            Length of the tube.
        c : ureg.Quantity {length: 1}
            Sum of the mechanical allowances plus corrosion and erosion
            allowances. Default is 0 m.
        eps : ureg.Quantity {length: 1}
            Absolute roughness for the tube. Default value for smooth
            pipe.
        """
        self.OD = OD
        self.D = OD.to(ureg.inch).magnitude
        self.wall = wall
        self.L = L
        self.eps = eps
        # Wall thickness under tolerance is 12.5% as per ASTM A999
        self.wall_tol = wall_tol or (0.125 * self.wall)
        self.T = wall - self.wall_tol
        self.c = c
        # c = Q_('0.5 mm') for unspecified machined surfaces
        # TODO add calculation for c based on thread depth c = h of B1.20.1
        self.type = 'Tube'

    @property
    def ID(self):
        """ureg.Quantity {length: 1} : Wall thickness of Pipe based on NPS table.
        """
        return self.OD - 2 * self.wall

    @property
    def area(self):
        """ureg.Quantity {length: 2} : Cross sectional area of pipe.
        """
        return circle_area(self.ID)

    @property
    def volume(self):
        """ureg.Quantity {length: 3} : Pipe inner volume.
        """
        return self.area * self.L

    def K(self, Re_):
        """ureg.Quantity {length: 1}: Resistance coefficient.
        """
        eps_r = self.eps / self.ID
        K = f_Darcy(Re_, eps_r) * self.L / self.ID
        return float(K)

    def f_T(self):
        """Calculate Darcy friction factor for complete turbulence for smooth
        pipe.

        Returns
        -------
        ureg.Quantity {dimensionless}
            Fully turbulent Darcy friction factor.
        """
        return 1 / (4 * log10(self.eps / (3.7 * self.ID))**2)

    def pressure_design_thick(self, P_int, P_ext=P_NTP, *, S, E, W, Y):
        """Calculate pressure design thickness for given pressure and pipe
        material based on B31.3 304.1.

        Parameters
        ----------
        P_int : ureg.Quantity {length: -1, mass: 1, time: -2}
            Internal pressure, absolute
        P_ext : ureg.Quantity {length: -1, mass: 1, time: -2}
            External pressure, absolute

        Returns
        -------
        ureg.Quantity {length: 1}
            Minimum required wall thickness.
        """
        logger.warning('Deprecated, use standalone function instead.')
        P_diff = P_int - P_ext
        return pressure_design_thick(self, P_diff, I=1, S=S, E=E, W=W, Y=Y)

    def pressure_rating(self, *, S, E, W, Y):
        """Calculate internal pressure rating.

        Based on B31.3 304.1.

        Returns
        -------
        ureg.Quantity {length: 1}
            Minimum required wall thickness.
        """
        return pressure_rating(self, S, E, W, Y)

    def __str__(self):
        return f'{self.type}, {self.OD:.3g~}x{self.wall:.3g~}, ' + \
            f'L={self.L:.3g~}'


class Pipe(Tube):
    """NPS pipe class.

    Pipe objects represent actual parts of the pipeline. The Pipe object
    will contain information such as OD, ID, wall thickness, and can be
    used to calculate flow coefficient K that is used for flow calculations.
    """

    def __init__(self,
                 D_nom,
                 SCH=40,
                 L=0 * ureg.m,
                 c=Q_('0 mm'),
                 eps=0.0018 * ureg.inch):
        """Generate `Pipe` object.

        Parameters
        ----------
        D_nom : float or ureg.Quantity {length: 1}
            Nominal diameter of piping; can be dimensionless or having a unit
            of length.
        SCH : int
            Pipe schedule. Default value is SCH 40 (STD).
        L : ureg.Quantity {length: 1}
            Pipe length
        c : ureg.Quantity {length: 1}
            Sum of the mechanical allowances plus corrosion and erosion
            allowances.
        eps : ureg.Quantity {length: 1}
            Absolute roughness for the tube. Default value for smooth
            pipe.
        """
        if isinstance(D_nom, ureg.Quantity):
            D = D_nom.magnitude
        else:
            D = D_nom
        OD = NPS_table[D]['OD']
        self.SCH = SCH
        # TODO Should I be using get here?
        wall = NPS_table[D].get(SCH)
        if wall is None:
            raise PipingError(f'SCH {SCH} not available for pipe size {D}.')
        super().__init__(OD, wall, L=L, c=c, eps=eps)
        self.D = D
        self.type = 'NPS pipe'

    def __str__(self):
        return f'{self.type} {self.D}" SCH {self.SCH}, L={self.L:.3~g}'


class CopperTube(Tube):
    """Copper tube.

    Parameters
    ----------
    OD : ureg.Quantity {length: 1}
        Outer diameter of the tube.
    wall : ureg.Quantity {length: 1}
        Wall thickness of the tube.
    L : ureg.Quantity {length: 1}
        Length of the tube.
    eps : ureg.Quantity {length: 1}
        Absolute roughness for the tube. Default value for smooth
        pipe.
    """

    def __init__(self, D_nom, type_='K', L=0 * ureg.m, eps=0.0018 * ureg.inch):
        if isinstance(D_nom, ureg.Quantity):
            D = D_nom.magnitude
        else:
            D = D_nom
        OD = COPPER_TABLE[D]['OD']
        wall = COPPER_TABLE[D][type_]
        c = 0 * ureg.inch  # Not affected by corrosion
        super().__init__(OD, wall, L=L, c=c, eps=eps)
        self.D = D
        self.type = 'Copper tube Type ' + type_


# class VJPipe(Pipe):
#     """Vacuum jacketed pipe.
#     """
#     def __init__(self, D_nom, *, SCH=5, L=0*ureg.m,
#                  VJ_D, VJ_SCH=5, c=0*ureg.inch):
#         """Generate Vacuum jacketed pipe object.

#         Parameters
#         ----------
#         D_nom : float or ureg.Quantity {length: 1}
#             Nominal diameter of the inner pipe.
#         SCH : int
#             Inner pipe schedule. Default value is SCH 40 (STD).
#         L : ureg.Quantity {length: 1}
#             Length of the inner pipe.
#         VJ_D : float or ureg.Quantity {length: 1}
#             Nominal diameter of the vacuum jacket.
#         VJ_SCH : int
#             Vacuum jacket pipe schedule. Default value is SCH 40 (STD).
#         c : ureg.Quantity {length: 1}
#             Sum of the mechanical allowances plus corrosion and erosion
#             allowances of the inner pipe.
#         """
#         super().__init__(D_nom, SCH, L)
#         self.VJ = Pipe(VJ_D, VJ_SCH, L)
#         self.type = 'VJ pipe'

#     def info(self):
#         return f'NPS {self.D}" SCH {self.SCH} with VJ {self.VJ.D}", ' + \
#             f'SCH {self.VJ.SCH}, L={self.L:.3~g}'


class CorrugatedPipe(Tube):
    """Corrugated pipe class.
    """

    def __init__(self, D_nom, L=0 * ureg.m):
        """Generate corrugated pipe object.

        Parameters
        ----------
        D_nom : ureg.Quantity {length: 1}
            Nominal diameter of the inner pipe.
        L : ureg.Quantity {length: 1}
            Length of the pipe.
        """
        # TODO DRY
        OD = D_nom
        logger.debug('For corrugated piping assumed OD = D')
        wall = 0 * ureg.m
        c = 0 * ureg.inch
        # Friction factor multiplicator usually in 2.2..2.6 range
        self.f_mult = 2.6
        super().__init__(OD, wall, L, c)
        self.type = 'Corrugated pipe'
        logger.debug('For corrugated piping assumed wall = 0')

    def K(self, Re_):
        """Return the friction loss coefficient for the corrugated pipe."""
        return self.f_mult * super().K(
            Re_)  # Multiplier 4 is used for corrugated pipe

    def branch_reinforcement(self):
        """Raise because branch-reinforcement checks are not implemented."""
        raise NotImplementedError('Branch reinforcement not implemented for'
                                  ' corrugated pipe')

    def pressure_design_thick(self):
        """Raise because wall-thickness design is not implemented."""
        raise NotImplementedError('Pressure design thickness not implemented'
                                  ' for corrugated pipe')

    def __str__(self):
        return f'Corrugated pipe D={self.OD:.3g~}, L={self.L:.3g~}'


class Entrance(PipingElement):
    """Pipe entrance, flush, sharp edged.
    """

    def __init__(self, ID, K=0.5):
        """Generate an pipe entrance.

        Parameters
        ----------
        ID : ureg.Quantity {length: 1}
            Inside diameter of the entrance.
        K : float
            Resistance coefficient. 0.5 for sharp entrance.
        """
        self.ID = ID
        self.L = 0 * ureg.m
        self._K = K
        self.type = 'Entrance'
        self.volume = 0 * ureg.ft**3

    @property
    def area(self):
        """Entrance flow area."""
        return circle_area(self.ID)

    def K(self, Re=None):
        """Return the entrance loss coefficient."""
        # TODO add Re handling
        return self._K

    def __str__(self):
        return f'{self.type}, {self.ID:.3g~}'

    # def __str__(self):
    #     return self.type


class Exit(Entrance):
    """Pipe exit, projecting or sharp-edged, or rounded.
    """

    def __init__(self, ID):
        """Generate pipe exit.

        Parameters
        ----------
        ID : ureg.Quantity {length: 1}
            Inside diameter of the exit.
        """
        self.ID = ID
        self.L = 0 * ureg.m
        self.type = 'Exit'
        self.volume = 0 * ureg.ft**3
        self._K = 1  # Crane TP-410, A-30

    def __str__(self):
        return f'Exit opening, {self.ID:.3g~}'


class Orifice(PipingElement):
    """Square-edged orifice plate
    """

    def __init__(self, ID):
        """Generate orifice.

        Parameters
        ----------
        ID : ureg.Quantity {length: 1}
            Inside diameter of the orifice.
        """
        self.Cd = 0.61  # Thin sharp edged orifice plate
        self.ID = ID
        self.L = 0 * ureg.m
        self._area = circle_area(ID)
        self.type = 'Orifice'
        self.volume = 0 * ureg.ft**3

    @property
    def area(self):
        """Orifice flow area."""
        return self._area

    def K(self, Re=None):
        """Return the orifice loss coefficient."""
        # TODO add Re handling
        return 1 / self.Cd**2

    def __str__(self):
        return f'Orifice, {self.ID:.3g~}'

    # def __str__(self):
    #     return f'{self.ID:.3g~} orifice'


class ConicOrifice(Orifice):
    """Conic orifice
    """

    def __init__(self, D, ID):
        """Generate conic orifice.

        Parameters
        ----------
        D :
        ID : ureg.Quantity {length: 1}
            Inside diameter of the orifice.
        """
        super().__init__(ID)
        if NPS_table[D]['OD'] >= 1 * ureg.inch:
            # For a smaller diameter using value for
            # square-edged plate (unfounded assumption)
            self.Cd = 0.73
            # Flow Measurements Engineering Handbook, Table 9.1, p. 9.16
        self.type = 'Conic orifice'

    def __str__(self):
        return f'Conic orifice, {self.ID:.3g~}'

    # def __str__(self):
    #     return f'{self.ID:.3g~} conic orifice'


class Annulus(PipingElement):
    """Annulus or tube-in-tube flow passage.

    Parameters
    ----------
    D1 : ureg.Quantity {length: 1}
        ID of the outer tube.
    D2 : ureg.Quantity {length: 1}
        OD of the inner tube.
    L : ureg.Quantity {length: 1}
        Length of the annulus tube.
    """

    def __init__(self, D1, D2, L=Q_('0m'), eps=0.0018 * ureg.inch):
        self.D1 = D1
        self.D2 = D2
        assert D1 > D2, 'D1 should be larger than D2'
        self.L = L
        assert D1 > D2
        self._area = pi / 4 * (D1**2 - D2**2)
        self.volume = self.area * L
        self.ID = D1 - D2  # Hydraulic diameter
        self.eps = eps

    @property
    def area(self):
        """Annulus flow area."""
        return self._area

    def K(self, Re_):
        """Return the annulus friction loss coefficient."""
        return Tube.K(self, Re_)

    def __str__(self):
        return f'Annulus D1={self.D1:.3g~}, D2={self.D2:.3g~}, L={self.L:.3g~}'

    # def __str__(self):
    #     return f'{self.D1:.3g~} x {self.D2:.3g~} annulus'


class Elbow(Tube):
    """
    NPS elbow fitting.
    MRO makes method K from PipeElbow class to override method from Pipe class.
    """

    def __init__(self,
                 OD,
                 wall=0 * ureg.inch,
                 c=0 * ureg.inch,
                 R_D=1.5,
                 N=1,
                 angle=90 * ureg.deg):
        """Generate a tube elbow object.

        Parameters
        ----------
        OD : ureg.Quantity {length: 1}
            Outer diameter of the tube.
        wall : ureg.Quantity {length: 1}
            Wall thickness of the tube.
        R_D : ureg.Quantity {length: 1}
            Elbow radius/diameter ratio
        N : int
            Number of elbows in the pipeline
        angle : ureg.Quantity {dimensionless}
            Number of elbows in the pipeline
        """
        self.R_D = R_D
        self.N = N
        self.angle = angle
        super().__init__(OD, wall, L=0 * ureg.m, c=c)
        self.L = R_D * self.ID * angle
        self.type = 'Tube elbow'

    def K(self, Re_):
        """
        Pressure drop in an elbow fitting.
        Based on Handbook of Hydraulic Resistance by I.E. Idelchik.
        """
        if self.angle <= 70 * ureg.deg:
            A1 = 0.9 * sin(self.angle)
        elif self.angle == 90 * ureg.deg:
            A1 = 1
        elif self.angle >= 100 * ureg.deg:
            A1 = 0.7 + 0.35 * self.angle / (90 * ureg.deg)
        else:
            logger.error('''Improper bend angle for elbow.
            90 degrees used instead: {}'''.format(self.angle))
            A1 = 1

        if self.R_D < 1:
            B1 = 0.21 * (self.R_D)**(-0.25)
        else:
            B1 = 0.21 * (self.R_D)**(-0.5)

        C1 = 1  # use different value for non-axis symmetric
        # Friction losses in the elbow
        K_frict = super().K(Re_)
        return (A1 * B1 * C1 + K_frict) * self.N

    def __str__(self):
        return f'{self.N}x {self.type}, {self.OD}"x{self.wall}", ' + \
            f'{self.angle.to(ureg.deg)}, R_D = {self.R_D}'


class PipeElbow(Elbow, Pipe):
    """
    NPS Elbow fitting.
    MRO makes method K from Elbow class to override method from Pipe class.
    """

    def __init__(self,
                 D_nom,
                 SCH=40,
                 c=0 * ureg.inch,
                 R_D=1.5,
                 N=1,
                 angle=90 * ureg.deg):
        """Generate a pipe elbow object.

        Parameters
        ----------
        D_nom : float or ureg.Quantity {length: 1}
            Nominal diameter of piping; can be dimensionless or having a unit
            of length.
        SCH : int
            Pipe schedule. Default value is SCH 40 (STD).
        R_D : ureg.Quantity {length: 1}
            Elbow radius/diameter ratio
        N : int
            Number of elbows in the pipeline
        angle : ureg.Quantity {dimensionless}
            Number of elbows in the pipeline
        """
        # D_nom and SCH go as positional arguments to Pipe __init__
        super().__init__(D_nom, SCH, c=c, R_D=R_D, N=N, angle=angle)
        self.type = 'NPS elbow'

    def __str__(self):
        return f'{self.N}x {self.type}, {self.D}" SCH {self.SCH}, ' + \
            f'{self.angle.to(ureg.deg)}, R_D = {self.R_D}'


class Tee(Tube):
    """
    Tee fitting.
    """

    def __init__(self,
                 OD,
                 wall=0 * ureg.inch,
                 c=0 * ureg.inch,
                 direction='thru',
                 N=1):
        """Generate a tee.

        Parameters
        ----------
        OD : ureg.Quantity {length: 1}
            Outer diameter of the tube.
        wall : ureg.Quantity {length: 1}
            Wall thickness of the tube.
        c : ureg.Quantity {length: 1}
            Sum of the mechanical allowances plus corrosion and erosion
            allowances of the inner pipe.
        N : int
            Number of tees in the pipeline
        """
        if direction in ['thru', 'through', 'run']:
            self.direction = 'run'
        elif direction in ['branch', 'side']:
            self.direction = 'branch'
        else:
            logger.error('''Tee direction is not recognized,
                         try "thru" or "branch": {}'''.format(direction))
        L = 0 * ureg.m
        super().__init__(OD, wall, L, c)
        self.N = N
        self.type = 'Tube tee'

    def K(self, Re=None):
        """Return the tee loss coefficient for run or branch flow."""
        # TODO Add Re handling
        if self.direction == 'run':
            K_ = 20 * self.f_T()  # Crane TP-410 p. A-29
        elif self.direction == 'branch':
            K_ = 60 * self.f_T()  # Crane TP-410 p. A-29
        return self.N * K_

    def __str__(self):
        return f'{self.type}, {self.OD}x{self.wall}, {self.direction}'


class PipeTee(Tee, Pipe):
    """
    NPS Tee fitting.
    MRO makes method K from Tee class to override method from Pipe class.
    """

    def __init__(self, D_nom, SCH=40, c=0 * ureg.inch, direction='thru', N=1):
        # D_nom and SCH go as positional arguments to Pipe __init__
        super().__init__(D_nom, SCH, c, direction)
        self.type = 'NPS tee'

    def info(self):
        """Return a compact text description of the NPS tee."""
        return f'{self.type}, {self.D}" SCH {self.SCH}, ' + \
            f'{self.direction}'


# TODO new, needs review
class DivRunTee(ctb.piping.PipeTee):
    """
    NPS Tee with diverging flow in run direction.
    flow_split : ratio of run flow to combined flow (m_dot2/m_dot1).
    """

    def __init__(self, D_nom, SCH=40, c=0 * u.inch, flow_split=0):
        # D_nom and SCH go as positional arguments to Pipe __init__
        super().__init__(D_nom, SCH, c, direction="run")
        self.type = "NPS div tee"
        self.fs = flow_split

    def info(self):
        return f'{self.type}, {self.D}" SCH {self.SCH}, ' + f"{self.direction}"

    def K(self, Re=None):
        fs = self.fs
        # Rennels 16.5
        K12_1 = 0.36 - 0.98 * fs + 0.62 * fs**2 + 0.03 * fs**8
        # Adapted from Rennels for combined flow
        K_eff = K12_1 + fs**2 - 1
        """ The loss coefficient of
        certain flow paths can actually have a negative value
        under certain flow conditions, which means that an
        energy increase has occurred in that flow path.
        Rennels 16, p. 178."""
        # Conservative approach K >= 0
        return max(K_eff, 0)


# TODO new, needs review
class ConvRunTee(ctb.piping.PipeTee):
    """
    NPS Tee with convergent flow in run direction.
    Conservatively assuming sharp edge r=0.
    flow_split : ratio of run flow to combined flow (m_dot2/m_dot1).
    """

    def __init__(self, D_nom, SCH=40, c=0 * u.inch, flow_split=0):
        # D_nom and SCH go as positional arguments to Pipe __init__
        super().__init__(D_nom, SCH, c, direction="run")
        self.type = "NPS conv tee"
        self.fs = flow_split

    def info(self):
        return f'{self.type}, {self.D}" SCH {self.SCH}, ' + f"{self.direction}"

    def K(self, Re=None):
        fs = self.fs
        # Rennels 16.22
        K21_1 = 1 - 0.95 * fs**2 - 2 * 0.08 * (fs - fs**2) - 2 * 0.23 * (1 - fs)
        # Adapted from Rennels for combined flow
        K_eff = K21_1 + 1 - fs**2
        return K_eff


class Valve(PipingElement):
    """
    Generic valve with known Cv.
    """

    def __init__(self, D, Cv):
        # TODO DRY
        self.D = D
        self.Cv = Cv
        self.OD = None
        self.ID = self.D
        self._area = circle_area(D)
        self.L = None
        self.type = 'Valve'
        self.volume = 0 * ureg.ft**3

    @property
    def area(self):
        """Valve reference flow area."""
        return self._area

    def K(self, Re=None):
        """Return the loss coefficient implied by the valve ``Cv``."""
        # TODO Add Re handling
        return Cv_to_K(self.Cv, self.D)

    def __str__(self):
        return f'{self.type}, {self.D}", Cv={self.Cv:.3g}'


# class GlobeValve(Pipe):
#     """
#     Globe valve.
#     """
#     def __init__(self, D):
#         super().__init__(D, None, None)
#         # ID for the valve is assumed equal to SCH40 ID:
#         self.ID = self.OD - 2*NPS_table[D].get(40)
#         self.type = 'Globe valve'
#         self._K = 340*self.f_T()  # Horizontal ball valve with beta = 1

#     @property
#     def volume(self):
#         return 0 * ureg.ft**3

#     def __str__(self):
#         return f'{self.type}, {self.D}"'

# class VCone(Pipe):
#     """
#     McCrometer V-Cone flowmeter.
#     """
#     def __init__(self, D, beta, Cf, SCH=40):
#         super().__init__(D, SCH, None)
#         self.beta = beta
#         self._Cf = Cf
#         self.type = 'V-cone flow meter'
#         # Equation is reverse-engineered from McCrometer V-Cone equations
#         self._K = 1/(self.beta**2/(1-self.beta**4)**0.5*self._Cf)**2


class PipingTransition(PipingElement):
    """
    Base class for pipe diameter transitions (contractions and enlargements).
    """

    def _init_transition(self, ID1, ID2, theta, transition_type):
        """
        Common initialization for diameter transitions.

        Parameters
        ----------
        ID1 : ureg.Quantity {length: 1}
            Upstream pipe inside diameter.
        ID2 : ureg.Quantity {length: 1}
            Downstream pipe inside diameter.
        theta : ureg.Quantity {dimensionless}
            Transition angle.
        transition_type : str
            Type of transition ('Contraction' or 'Enlargement').
        """
        # Validate angle (common to both)
        if theta <= 0 * ureg.deg or theta > 180 * ureg.deg:
            raise ValueError(f"Transition angle must be in range (0°, 180°], "
                             f"got {theta}")

        self.ID1 = ID1
        self.ID2 = ID2
        self.theta = theta
        self.beta = beta(ID1, ID2)
        self.type = transition_type
        self.OD = None

        # Use smaller diameter for area reference
        self.ID = min(ID1, ID2)
        self._area = circle_area(self.ID)

        # Calculate axial length
        self.L = abs(ID1 - ID2) / (2 * tan(theta / 2))

        # Calculate internal volume (truncated cone)
        r1 = ID1 / 2
        r2 = ID2 / 2
        self.volume = pi * self.L / 3 * (r1**2 + r1 * r2 + r2**2)

    def __str__(self):
        """
        String representation of the piping transition.

        Returns
        -------
        str
            Human-readable description of the contraction.
        """
        return (
            f'{self.type}, {self.theta.to(ureg.deg)} from '
            f'{self.ID1.to(ureg.inch):.3f} to {self.ID2.to(ureg.inch):.3f}')

    def __repr__(self):
        """
        Detailed string representation for debugging.

        Returns
        -------
        str
            Detailed representation showing all key parameters.
        """
        return (f"Contraction(ID1={self.ID1}, ID2={self.ID2}, "
                f"theta={self.theta})")


class Contraction(PipingTransition):
    """
    Sudden and gradual pipe contraction fitting based on Crane TP-410.

    This class represents pipe contractions that reduce flow area from a larger
    upstream pipe to a smaller downstream pipe. The pressure loss coefficient
    is calculated based on the contraction angle and diameter ratio according
    to Crane TP-410 standards.

    Parameters
    ----------
    ID1 : ureg.Quantity {length: 1}
        Inside diameter of upstream (larger) pipe.
    ID2 : ureg.Quantity {length: 1}
        Inside diameter of downstream (smaller) pipe.
    theta : ureg.Quantity {dimensionless}, optional
        Total contraction angle (included angle), by default 180°.
        Valid range is 0° < theta ≤ 180°.

    Attributes
    ----------
    beta : float
        Diameter ratio (ID2/ID1), dimensionless.
    theta : ureg.Quantity {dimensionless}
        Contraction angle.
    type : str
        Element type identifier.
    ID1 : ureg.Quantity {length: 1}
        Upstream pipe inside diameter.
    ID2 : ureg.Quantity {length: 1}
        Downstream pipe inside diameter.
    ID : ureg.Quantity {length: 1}
        Minimum (downstream) inside diameter.
    L : ureg.Quantity {length: 1}
        Axial length of contraction.
    volume : ureg.Quantity {length: 3}
        Internal volume of the contraction.

    Notes
    -----
    The pressure loss coefficient K is calculated using different formulas
    depending on the contraction angle:

    For θ ≤ 45°:
    .. math:: K = 0.8 \\sin(\\theta/2) (1 - \\beta^2)

    For 45° < θ ≤ 180°:
    .. math:: K = 0.5 (1 - \\beta^2) \\sqrt{\\sin(\\theta/2)}

    Where β = ID2/ID1 is the diameter ratio.

    The axial length is calculated as:
    .. math:: L = \\frac{|ID_1 - ID_2|}{2 \\tan(\\theta/2)}

    References
    ----------
    Crane Technical Paper No. 410 (TP-410), Flow of Fluids Through Valves,
    Fittings, and Pipe, Section A-26.

    Examples
    --------
    >>> import CryoToolBox as ctb
    >>> u = ctb.ureg
    >>> # Sudden contraction from 4" to 2" pipe
    >>> contraction = ctb.piping.Contraction(4*u.inch, 2*u.inch)
    >>> contraction.beta
    0.5
    >>> contraction.K()
    0.375

    >>> # Gradual 30° contraction
    >>> gradual = ctb.piping.Contraction(4*u.inch, 2*u.inch, 30*u.deg)
    >>> gradual.K()
    0.1552...
    """

    def __init__(self, ID1, ID2, theta=ureg('180 deg')):
        """
        Initialize contraction fitting.

        Parameters
        ----------
        ID1 : ureg.Quantity {length: 1}
            Inside diameter of upstream pipe.
        ID2 : ureg.Quantity {length: 1}
            Inside diameter of downstream pipe.
        theta : ureg.Quantity {dimensionless}, optional
            Contraction angle, by default 180°.

        Raises
        ------
        ValueError
            If ID1 <= ID2 (not a contraction).
            If theta is outside valid range (0°, 180°].
        """
        # Input validation
        if ID1 <= ID2:
            raise ValueError(f"ID1 ({ID1}) must be greater than ID2 ({ID2}) "
                             "for a contraction")

        if theta <= 0 * ureg.deg or theta > 180 * ureg.deg:
            raise ValueError(f"Contraction angle must be in range (0°, 180°], "
                             f"got {theta}")

        self._init_transition(ID1, ID2, theta, 'Contraction')

    @property
    def area(self):
        """
        Cross-sectional area of the downstream (smaller) pipe.

        Returns
        -------
        ureg.Quantity {length: 2}
            Flow area based on downstream diameter.
        """
        return self._area

    def K(self, Re=None):
        """
        Calculate pressure loss coefficient for the contraction.

        Parameters
        ----------
        Re : float, optional
            Reynolds number. Currently not implemented but reserved
            for future Reynolds number corrections.

        Returns
        -------
        float
            Dimensionless pressure loss coefficient based on downstream
            velocity head.

        Notes
        -----
        The loss coefficient is calculated using Crane TP-410 formulas:

        - For θ ≤ 45°: K = 0.8 sin(θ/2) (1 - β²)
        - For θ > 45°: K = 0.5 (1 - β²) √sin(θ/2)

        Where β = ID2/ID1 is the diameter ratio.

        Raises
        ------
        ValueError
            If theta > 180° (invalid contraction angle).

        Examples
        --------
        >>> import CryoToolBox as ctb
        >>> u = ctb.ureg
        >>> contraction = Contraction(4*u.inch, 2*u.inch, 90*u.deg)
        >>> contraction.K()
        0.3153...
        """
        # TODO: Add Re handling for Reynolds number corrections
        if Re is not None:
            logger.debug("Reynolds number correction not yet implemented")

        if self.theta <= 45 * ureg.deg:
            # Crane TP-410 A-26, Formula 1 for gradual contractions
            K_ = 0.8 * sin(self.theta / 2) * (1 - self.beta**2)
        elif self.theta <= 180 * ureg.deg:
            # Crane TP-410 A-26, Formula 2 for sudden contractions
            K_ = 0.5 * (1 - self.beta**2) * sqrt(sin(self.theta / 2))
        else:
            raise ValueError(f'Contraction angle cannot exceed 180°, '
                             f'got {self.theta.to(ureg.deg)}')

        return float(K_)


class Enlargement(PipingTransition):
    """
    Sudden and gradual pipe enlargement fitting based on Crane TP-410.

    This class represents pipe enlargements that increase flow area from a smaller
    upstream pipe to a larger downstream pipe. The pressure loss coefficient
    is calculated based on the enlargement angle and diameter ratio.

    Parameters
    ----------
    ID1 : ureg.Quantity {length: 1}
        Inside diameter of upstream (smaller) pipe.
    ID2 : ureg.Quantity {length: 1}
        Inside diameter of downstream (larger) pipe.
    theta : ureg.Quantity {dimensionless}, optional
        Total enlargement angle (included angle), by default 180°.

    Notes
    -----
    For enlargements, the pressure loss coefficient is based on upstream
    velocity head and uses different formulas than contractions.
    """

    def __init__(self, ID1, ID2, theta=ureg('180 deg')):
        """
        Initialize enlargement fitting.

        Parameters
        ----------
        ID1 : ureg.Quantity {length: 1}
            Inside diameter of upstream (smaller) pipe.
        ID2 : ureg.Quantity {length: 1}
            Inside diameter of downstream (larger) pipe.
        theta : ureg.Quantity {dimensionless}, optional
            Enlargement angle, by default 180°.

        Raises
        ------
        ValueError
            If ID1 >= ID2 (not an enlargement).
            If theta is outside valid range (0°, 180°].
        """
        # Enlargement-specific validation
        if ID1 >= ID2:
            raise ValueError(f"ID2 ({ID2}) must be greater than ID1 ({ID1}) "
                             "for an enlargement")

        # Use shared initialization
        self._init_transition(ID1, ID2, theta, 'Enlargement')

    @property
    def area(self):
        """
        Cross-sectional area of the upstream (smaller) pipe.

        Returns
        -------
        ureg.Quantity {length: 2}
            Flow area based on upstream diameter for enlargements.
        """
        return circle_area(self.ID1)  # Use upstream area for enlargements

    def K(self, Re=None):
        """
        Calculate pressure loss coefficient for the enlargement.

        Parameters
        ----------
        Re : float, optional
            Reynolds number. Currently not implemented.

        Returns
        -------
        float
            Dimensionless pressure loss coefficient based on upstream
            velocity head.

        Notes
        -----
        Enlargement formulas differ from contractions and are based on
        upstream velocity head.
        """
        # Enlargement-specific K calculation
        # (Implementation depends on your specific enlargement formulas)
        if self.theta <= 45 * ureg.deg:
            # Gradual enlargement formula
            K_ = 2.6 * sin(self.theta / 2) * (1 - self.beta**2)**2
        else:
            # Sudden enlargement formula: K = (1 - β²)²
            K_ = (1 - self.beta**2)**2

        return float(K_)


class PackedBed(PipingElement):
    """Packed bed piping element.

    Attributes
    ----------
    ID : ureg.Quantity {length: 1}
        Inner diameter of the shell of the packed bed.
    L : ureg.Quantity {length: 1}
        Height of the packed bed.
    D_part : ureg.Quantity {length: 1}
        Spherical equivalent particle diameter.
    eps : float
        Void fraction (porosity) of the bed.
    """

    def __init__(self, ID, height, D_part, eps):
        self.ID = ID
        self.OD = self.ID
        self.L = height
        self.D_part = D_part
        self.eps = eps
        self.type = 'Packed bed'

    @property
    def area(self):
        """Packed-bed cross-sectional area."""
        return pi * self.ID**2 / 4

    def f(self, Re_s):
        """Calculate packed bed friction factor."""
        return 150 / self.Re_mod(Re_s) + 1.75

    def Re_mod(self, Re_s):
        """Calculate modified Reynolds number for the packed bed.

        Parameters
        ----------
        Re_s : Quantity {dimensionless} or float
            Superficial Re number; Re_s = U_s*ID*rho/mu,
            where U_s - superficial velocity and ID - shell ID.
        """
        Re_ = Re_s * self.D_part / (self.ID * (1 - self.eps))
        return Re_.to_base_units()

    def K(self, Re_s):
        """Calculate resistance coefficient for the packed bed."""
        K_ = 2*self.f(Re_s)*self.L*(1-self.eps) / \
            (self.D_part*self.eps**3)
        return K_.to_base_units()

    def __str__(self):
        return (f'{self.type} ID={self.ID:.3g~}, L={self.L:.3g~}, '
                f'eps={self.eps:.3g}, D={self.D_part:.3g~}')


@dataclass
class LineContext:
    """Pipeline context: system type, dimensions, and units."""
    system: str
    dimensions: dict[str, float]
    length_unit: pint.Unit = ureg.m

    @classmethod
    def from_string(cls, description: str, length_unit: str):
        """
        Parse a pipeline description string into a ``LineContext``.

        Supported formats
        -----------------
        NPS pipe format:
            ``"<NPS> SCH <schedule>"``

        Tube format:
            ``"<OD> x <wall>"``

        The parser also supports:
        - fractional dimensions (e.g. ``1/2``)
        - quoted inch notation (e.g. ``1/2"``)
        - explicit engineering units compatible with ``pint``

        Parameters
        ----------
        description:
            Pipeline or tube size description.

        length_unit:
            Default length unit used for unit normalization.

        Returns
        -------
        LineContext
            Parsed pipeline context containing the sizing system,
            dimensional values, and normalized units.

        Examples
        --------
        NPS pipe descriptions::

            "2 SCH 40"
            "6 SCH 80"
            '1/2" SCH 160'

        Resulting contexts::

            LineContext(
                system="NPS",
                dimensions={"D_nom": 2.0, "SCH": 40},
                length_unit=<Unit('inch')>
            )

        Tube descriptions::

            "1 in x 0.065 in"
            '1/2" x 0.035"'
            "12 mm x 1 mm"
            "25.4 mm x 2.11 mm"

        Resulting contexts::

            LineContext(
                system="tube",
                dimensions={
                    "OD": <Quantity(1, 'inch')>,
                    "wall": <Quantity(0.065, 'inch')>
                },
                length_unit=<Unit('inch')>
            )

        Raises
        ------
        ValueError
            If the description string does not match a supported format.
        """
        desc = description.strip().replace('"', ' inch')
        desc = cls._fraction_to_decimal(desc)
        if m := NPS_PATTERN.fullmatch(desc):
            return cls(system='NPS',
                       dimensions={
                           'D_nom': float(m.group(1)),
                           'SCH': int(m.group(2))
                       },
                       length_unit=Q_(length_unit).u)

        if m := TUBE_PATTERN.fullmatch(desc):
            OD, wall = map(Q_, m.groups())
            return cls(system='tube',
                       dimensions={
                           'OD': OD,
                           'wall': wall
                       },
                       length_unit=Q_(length_unit).u)

        raise ValueError(f'Unrecognized context string: {description}')

    @staticmethod
    def _fraction_to_decimal(s: str) -> str:
        """Convert common fractions like '1/2' to decimal notation."""
        import re
        fraction_pattern = re.compile(r'\b(\d+)/(\d+)\b')
        def replace_fraction(match):
            numerator = int(match.group(1))
            denominator = int(match.group(2))
            return str(numerator / denominator)
        return fraction_pattern.sub(replace_fraction, s)

    def __getattr__(self, name: str):
        """Allow attribute-style access to dimensions."""
        if name in self.dimensions:
            return self.dimensions[name]
        raise AttributeError(
            f"'{type(self).__name__}' has no attribute '{name}'")

    def __str__(self):
        """Return a concise, human-readable summary of the line context."""
        unit_str = f"[{self.length_unit:~P}]" if isinstance(
            self.length_unit, pint.Unit) else f"[{self.length_unit}]"
        if self.system == "NPS":
            d_nom = self.dimensions.get("D_nom")
            sch = self.dimensions.get("SCH")
            if d_nom is not None and sch is not None:
                return f"NPS {d_nom:g} SCH {sch}, L {unit_str}"
            return f"NPS line (incomplete: {self.dimensions}) {unit_str}"

        elif self.system.lower() == "tube":
            od = self.dimensions.get("OD")
            wall = self.dimensions.get("wall")
            if od is not None and wall is not None:
                return f"{od:~P} x {wall:~P} tube, L {unit_str}"
            return f"Tube line (incomplete: {self.dimensions}) {unit_str}"

        # Fallback for unrecognized system types
        dims = ", ".join(f"{k}={v}" for k, v in self.dimensions.items())
        return f"{self.system} line ({dims}), L {unit_str}"


def create_element(description, ctx: LineContext):
    """Create a piping element from a short textual description.

    Parameters
    ----------
    description : str or float
        Short descriptor such as ``"elbow"``, ``"tee_b"``, ``"cv=10"``, or a
        numeric length for a straight run.
    ctx : LineContext
        Parsed line context that supplies dimensions and system type.

    Returns
    -------
    PipingElement
        Newly constructed piping element.
    """
    if isinstance(description, str):
        description = description.lower().strip()
    if isinstance(description, (int, float)):
        if ctx.system == 'tube':
            return Tube(ctx.OD, wall=ctx.wall, L=description * ctx.length_unit)
        else:
            return Pipe(ctx.D_nom,
                        SCH=ctx.SCH,
                        L=description * ctx.length_unit)
    elif description.startswith('elbow'):
        if ctx.system == 'tube':
            return Elbow(ctx.OD, wall=ctx.wall)
        else:
            return PipeElbow(ctx.D_nom, SCH=ctx.SCH)
    elif description.startswith('tee'):
        if description[-1] == 'r':
            direction = 'run'
        elif description[-1] == 'b':
            direction = 'branch'
        else:
            raise ValueError(
                f'Expected r for run or b for branch: {description[-1]}')
        if ctx.system == 'tube':
            return Tee(ctx.OD, wall=ctx.wall, direction=direction)
        else:
            return PipeTee(ctx.D_nom, SCH=ctx.SCH, direction=direction)
    elif description.startswith('cv'):
        Cv = float(description.split('=')[1])
        if ctx.system == 'tube':
            return Valve(ctx.OD, Cv=Cv)
        else:
            return Valve(ctx.D_nom * ureg.inch, Cv=Cv)
    else:
        raise ValueError(f'Element description not recognized: {description}')


class ParallelPlateRelief:
    """Simple model of a parallel-plate relief valve assembly."""

    def __init__(self, Springs, Plate, Supply_pipe):
        """Initialize a parallel-plate relief valve model.

        Parameters
        ----------
        Springs : dict
            Spring data with the following keys:

            ``N`` : int
                Number of springs.
            ``k`` : ureg.Quantity {mass: 1, time: -2}
                Spring rate (force per unit displacement).
            ``dx_precomp`` : ureg.Quantity {length: 1}
                Spring pre-compression displacement.
        Plate : dict
            Plate data with the following keys:

            ``OD_plate`` : ureg.Quantity {length: 1}
                Outer diameter of the plate.
            ``OD_O_ring`` : ureg.Quantity {length: 1}
                Effective sealing diameter at the O-ring before lift.
            ``W_plate`` : ureg.Quantity {mass: 1, length: 1, time: -2}
                Plate weight treated as a force.
        Supply_pipe : Tube or Pipe
            Upstream supply element that defines the required vent area.
        """
        self._validate_springs(
            Springs['k'],
            Springs['dx_precomp'],
        )
        self._validate_plate(
            Plate['OD_plate'],
            Plate['OD_O_ring'],
            Plate['W_plate'],
        )
        self.Springs = Springs
        self.Plate = Plate
        self.Supply_pipe = Supply_pipe

    @staticmethod
    @ureg.check('[mass] / [time]**2', '[length]')
    def _validate_springs(k, dx_precomp):
        """Validate spring quantities used by the relief model."""

    @staticmethod
    @ureg.check('[length]', '[length]', '[mass] * [length] / [time]**2')
    def _validate_plate(OD_plate, OD_O_ring, W_plate):
        """Validate plate quantities used by the relief model."""

    def P_set(self):
        """Calculate the set pressure required to start lifting the plate."""
        # Before lifting pressure affects area within O-Ring OD
        A_lift = pi * self.Plate['OD_O_ring']**2 / 4
        F_precomp = self.Springs['N'] * self.Springs['k'] *\
            self.Springs['dx_precomp']
        # Force required to lift the plate
        F_lift = F_precomp + self.Plate['W_plate']
        self.F_lift = F_lift
        P_set = F_lift / A_lift
        return P_set.to(ureg.psi)

    def P_open(self):
        """Calculate the pressure required to fully open the relief valve."""
        # compression required to provide vent area equal to supply pipe area
        dx_open = self.Supply_pipe.area / (pi * self.Plate['OD_plate'])
        # Force at fully open
        F_open = self.F_lift = self.Springs['N'] * self.Springs['k'] * dx_open
        # At fully open pressure is distributed as:
        # Full pressure for up to supply pipe diameter
        # Linear fall off up to plate OD
        A_open = self.Supply_pipe.area + pi / 8 * (self.Plate['OD_plate']**2 -
                                                   self.Supply_pipe.ID**2)
        P_open = F_open / A_open
        return P_open.to(ureg.psi)


# Supporting functions used for flow rate and pressure drop calculations.
def f_Darcy(Re_, eps_r, method='churchill'):
    """Calculate Darcy friction factor using Serghide solution to
    Colebrook equation.

    See Crane TP-410 2013, equation 6-6.

    Parameters
    ----------
    Re_ : float or Quantity {dimensionless}
        Reynolds number
    eps_r : float or Quantity {dimensionless}
        Absolute roughness of the pipe
    method : str
        Friction factor formula name

    Returns
    -------
    float
        Darcy friction coefficient
    """
    if Re_ <= 2100:
        return 64 / Re_
    if method == 'churchill':
        return churchill(Re_, eps_r)
    elif method == 'serghide':
        return serghide(Re_, eps_r)


def churchill(Re_, eps_r):
    """Calculate Darcy friction factor using modified Churchill formula.
    See 8.5.2 of "Pipe flow, A Practical and Comprehensive Guide", Rennels,
    Hobart, Hudson, 2012.

    Parameters
    ----------
    Re_ : float or Quantity {dimensionless}
        Reynolds number
    eps_r : float or Quantity {dimensionless}
        Relative roughness of the pipe

    Returns
    -------
    float
        Darcy friction coefficient
    """
    A1 = 0.883 * log(Re_)**1.282 / Re_**1.007
    A2 = 0.27 * eps_r
    A3 = -110 * eps_r / Re_
    A = (0.8687 * log(A1 + A2 + A3))**16
    B = (13269 / Re_)**16
    f = ((64 / Re_)**12 + 1 / (A + B)**(3 / 2))**(1 / 12)
    return f


def serghide(Re_, eps_r):
    """Calculate Darcy friction factor using Serghide solution to
    Colebrook equation.

    See Crane TP-410 2013, equation 6-6.

    Parameters
    ----------
    Re_ : float or Quantity {dimensionless}
        Reynolds number
    eps_r : float or Quantity {dimensionless}
        Relative roughness of the pipe

    Returns
    -------
    float
        Darcy friction coefficient
    """
    A = -2 * log10(eps_r / 3.7 + 12 / Re_)
    B = -2 * log10(eps_r / 3.7 + 2.51 * A / Re_)
    C = -2 * log10(eps_r / 3.7 + 2.51 * B / Re_)
    f = (A - (B - A)**2 / (C - 2 * B + A))**(-2)
    return f


def K_piping(m_dot, fluid, piping):
    """Calculate resistance coefficient converted to the area of the first element.

    Parameters
    ----------
    piping : List[PipingElement]
    Returns
    -------
    tuple
        K0 : converted resistance coefficient of the piping
        A0 : area of the first element, basis for conversion
    """
    K0 = 0 * ureg.dimensionless
    try:
        A0 = piping[0].area  # using area of the first element as base
    except IndexError:
        raise IndexError('Piping has no elements! '
                         'Use Piping.add to add sections to piping.')
    for element in piping:
        Re_ = Re(fluid, m_dot, element.ID, element.area)
        K_el = element.K(Re_) * (A0 / element.area)**2
        K0 += K_el
    return (K0.to_base_units(), A0)


def rc(fluid):
    """Calculate critical pressure drop for the given fluid."""
    k = fluid.gamma
    rc = (2 / (k + 1))**(k / (k - 1))
    return rc


def dP_incomp(m_dot, fluid, piping):
    """Calculate pressure drop of incompressible flow through piping.
    Lumped method using Darcy equation is used.
    """
    P_0 = fluid.P
    T_0 = fluid.T
    rho_0 = fluid.Dmass
    K, area = K_piping(m_dot, fluid, piping)
    w = m_dot / (rho_0 * area)
    return dP_Darcy(K, rho_0, w)


def dP_Darcy(K, rho, w):
    """
    Calculate pressure drop using the Darcy-Weisbach equation.

    This function calculates the pressure drop across a pipe fitting or
    section using the standard form of the Darcy-Weisbach equation with
    a resistance coefficient K.

    Parameters
    ----------
    K : float
        Dimensionless resistance coefficient (loss coefficient).
        Typical values:
        - Sharp-edged entrance: K ≈ 0.5
        - Well-rounded entrance: K ≈ 0.04
        - 90° elbow: K ≈ 0.9
        - Gate valve (fully open): K ≈ 0.15
    rho : ureg.Quantity {length: -3, mass: 1}
        Fluid density at flow conditions.
    w : ureg.Quantity {length: 1, time: -1}
        Flow velocity (speed) at the reference location.

    Returns
    -------
    ureg.Quantity {length: -1, mass: 1, time: -2}
        Pressure drop in psi. Positive value indicates pressure loss
        in the direction of flow.

    Notes
    -----
    The Darcy-Weisbach equation for pressure drop is:

    .. math:: \\Delta P = K \\frac{\\rho w^2}{2}

    where:
    - K is the dimensionless loss coefficient
    - ρ is the fluid density
    - w is the flow velocity

    This equation assumes:
    - Incompressible flow
    - Steady-state conditions
    - K value appropriate for the flow conditions (Reynolds number)

    The pressure drop represents the mechanical energy loss due to
    friction, turbulence, and flow separation.

    References
    ----------
    - Crane Technical Paper No. 410 (TP-410)

    Examples
    --------
    >>> import CryoToolBox as ctb
    >>> u = ctb.ureg
    >>> # Pressure drop across a 90° elbow
    >>> K_elbow = 0.2
    >>> rho_water = 1000 * u.kg / u.m**3
    >>> velocity = 2.5 * u.m / u.s
    >>> dP_Darcy(K_elbow, rho_water, velocity)
    <Quantity(6.25, 'millibar')>
    """
    # Input validation
    if K < 0:
        raise ValueError(
            f"Resistance coefficient K must be non-negative, got {K}")
    if rho.magnitude <= 0:
        raise ValueError(f"Density must be positive, got {rho}")
    if w.magnitude < 0:
        raise ValueError(f"Velocity magnitude must be non-negative, got {w}")

    dP = K * rho * w**2 / 2
    return dP.to(ureg.mbar)


def m_dot_incomp(fluid, piping, P_out=P_NTP, guess=1 * ureg.g / ureg.s):
    '''Calculate mass flow through the piping using initial conditions
    at the beginning of piping.

    Calculation is based on Crane TP-410, p. 1.9.
    Net expansion factor Y is conservatively assumed as 1.
    Mass flow is calculated using Darcy equation.

    Parameters
    ----------
    P_out : ureg.Quantity {length: -1, mass: 1, time: -1}
        Exit pressure of the piping.
    guess : ureg.Quantity {mass: 1, time: -1}
        guess value for the mass flow rate

    Returns
    -------
    ureg.Quantity : {mass: 1, time: -1}
    '''
    P_0 = fluid.P
    dP = P_0 - P_out
    if P_0 <= P_out:
        raise HydraulicError(f'Input pressure less or equal to output: \
        {P_0.to(ureg.Pa):.3g}, {P_out.to(ureg.Pa):.3g}')
    elif dP / P_0 > 0.4:
        raise HydraulicError(f'Estimated pressure drop {dP/P_0:.3g~} exceeds '
                             '40% limit for incompressible flow.')

    def to_solve(m_dot_gs, P_in_Pa, P_out_Pa):
        dP_calc = dP_incomp(m_dot_gs * ureg.g / ureg.s, fluid, piping)
        dP_given = P_in_Pa - P_out_Pa
        return dP_given - dP_calc.m_as(ureg.Pa)

    P_in_Pa = P_0.m_as(ureg.Pa)
    P_out_Pa = P_out.m_as(ureg.Pa)
    args = (P_in_Pa, P_out_Pa)  # arguments passed to to_solve
    x0 = guess.m_as(ureg.g / ureg.s)
    x1 = x0 * 2  # Usually doubling the flow is OK estimate
    solution = root_scalar(to_solve, args, x0=x0, x1=x1)
    m_dot_ = solution.root * ureg.g / ureg.s
    return m_dot_


def m_dot_isot(fluid,
               pipe,
               P_out=P_NTP,
               m_dot_g=1 * ureg.g / ureg.s,
               tol=1e-6):
    """Calculate mass flow rate through piping for isothermal compressible
    flow.

    See 4.4 of "Pipe flow, A Practical and Comprehensive Guide", Rennels,
    Hobart, Hudson, 2012.

    Parameters
    ----------
    fluid : ThermState
        Inlet fluid conditions
    pipe : Pipe
    P_out : ureg.Quantity {length: -1, mass: 1, time: -1}
        Exit pressure of the piping.

    Returns
    -------
    Quantity {length: -1, mass: 1, time: -2}
        Pressure drop
    """
    P1 = fluid.P
    P2 = P_out
    pressure_tol = 1e-12
    if float(abs(1 - P2 / P1)) <= pressure_tol:
        return 0 * ureg.g / ureg.s
    if P1 < P2:
        raise HydraulicError(f'Input pressure less than output: '
                             f'{P1.to(ureg.Pa):.3g}, '
                             f'{P2.to(ureg.Pa):.3g}')
    T = fluid.T
    R = fluid.specific_gas_constant
    K = pipe.K(Re(fluid, m_dot_g, pipe.ID, pipe.area))
    A = pipe.area
    m_dot = A * ((P1**2 - P2**2) / (R * T * (2 * log(P1 / P2) + K)))**0.5
    if abs(m_dot - m_dot_g) / m_dot > tol:
        m_dot = m_dot_isot(fluid, pipe, P_out, m_dot, tol)
    return m_dot.to(ureg.g / ureg.s)


def dP_isot(m_dot, fluid, pipe, tol=1e-6):
    """Calculate pressure drop through piping for isothermal compressible
    flow.

    See 4.4 of "Pipe flow, A Practical and Comprehensive Guide", Rennels,
    Hobart, Hudson, 2012.

    Parameters
    ----------
    m_dot : Quantity {mass: 1, time: -1}
        mass flow rate
    fluid : ThermState
        Inlet fluid conditions
    pipe : Pipe
    tol : float
        Accuracy of the calculation.

    Returns
    -------
    Quantity {length: -1, mass: 1, time: -2}
        Pressure drop
    """
    R = fluid.specific_gas_constant
    T = fluid.T
    P1 = fluid.P
    A = pipe.area
    if m_dot < 0 * ureg.kg / ureg.s:
        raise HydraulicError(
            f'Isothermal pressure drop requires non-negative flow: {m_dot}.')
    if m_dot == 0 * ureg.kg / ureg.s:
        return 0 * P1

    v = m_dot / (fluid.Dmass * A)
    if fluid.phase != 6:  # Mach undefined at saturated vapor boundary
        if Mach(fluid, v) > 1 / (fluid.gamma):
            raise ChokedFlow(
                'No real outlet pressure satisfies the isothermal flow equation '
                f'for m_dot={m_dot.to(ureg.g / ureg.s):.3g~}.')

    K = pipe.K(Re(fluid, m_dot, pipe.ID, pipe.area))

    C_Pa2 = (m_dot**2 * R * T / A**2).m_as(ureg.Pa**2)
    P1_Pa = P1.m_as(ureg.Pa)

    def residual(P2_Pa):
        return (P1_Pa**2 - P2_Pa**2 -
                C_Pa2 * (2 * log(P1_Pa / P2_Pa) + K))

    P2_peak = C_Pa2**0.5
    if P2_peak >= P1_Pa or residual(P2_peak) < 0:
        raise ChokedFlow(
            'No real outlet pressure satisfies the isothermal flow equation '
            f'for m_dot={m_dot.to(ureg.g / ureg.s):.3g~}.')

    if abs(residual(P2_peak)) <= tol * P1_Pa**2:
        P2 = P2_peak * ureg.Pa
    else:
        solution = root_scalar(residual, bracket=(P2_peak, P1_Pa))
        if not solution.converged:
            raise HydraulicError('Could not solve isothermal outlet pressure.')
        P2 = solution.root * ureg.Pa

    return P1 - P2


def Mach(fluid, v):
    """Calculate Mach number for given static conditions of the fluid.


    Parameters:
    -----------
    fluid : ThermState
        Fluid state at static temperature and pressure
    v : Quantity, {length: 1, time: -1}
    """
    M = v / fluid.speed_sound
    return float(M)


def Mach_total(fluid, m_dot, area):
    """Calculate Mach number for total temperature and pressure.

    Parameters:
    -----------
    fluid : ThermState
        Fluid state at total temperature and pressure
    """
    k = float(fluid.gamma)
    T = fluid.T
    P = fluid.P
    Z = fluid.Z
    R = ureg.molar_gas_constant / fluid.molar_mass
    B = m_dot / area * (Z * R / k)**0.5
    M_core = float(B * T**0.5 / P)
    if M_core < 1e-6:
        return M_core

    # TODO confirm M_core_sonic calculation is correct
    M_core_sonic = (1 + (k - 1) / 2)**(-(k + 1) / (2 * (k - 1)))
    if M_core > M_core_sonic:
        raise ChokedFlow('Total-state mass flux exceeds the sonic limit.')

    def to_solve(Msq):
        try:
            res = M_core**2 * (1 + Msq * (k - 1) / 2)**((k + 1) /
                                                        (k - 1)) - Msq
        except RuntimeWarning:
            res = float('nan')
        return res

    bracket = [0, 1]
    try:
        solution = root_scalar(to_solve, bracket=bracket)
    except ValueError as exc:
        raise HydraulicError('Could not solve Mach number from total '
                             'conditions.') from exc
    M_root = solution.root**0.5
    return M_root


def K_lim(M, k):
    """Calculate max resistance coefficient of a pipe.
    """
    if M == 0:
        raise ValueError('K_lim is undefined for Ma=0.')
    A = (1 - M**2) / (k * M**2)
    B = (k + 1) / (2 * k)
    C = (k + 1) * M**2
    D = 2 + (k - 1) * M**2
    K = A + B * log(C / D)
    return K


def M_Klim(K, k):
    """Solve for Mach number that corresponds to a resistance limit ``K``."""

    if K < 0:
        raise HydraulicError(f"Resistance coefficient value can't be less \
        than 0: {K}")
    K = float(K)
    k = float(k)
    if K == 0:
        return 1

    # TODO confirm M_asymptotic calculation is correct
    M_asymptotic = (1 / (k * K))**0.5
    if M_asymptotic < 1e-6:
        return M_asymptotic

    def to_solve(M):
        if M == 0:
            return float('-inf')
        return K - K_lim(M, k)

    bracket = [0, 1]
    solution = root_scalar(to_solve, bracket=bracket)
    M = solution.root
    return M


def M_complex(M, k):
    """Return the isentropic compressibility term ``1 + M^2 (k - 1) / 2``."""

    return 1 + M**2 * (k - 1) / 2


def P_from_M(P1, M1, M2, k):
    """Calculate static pressure from inlet static pressure and Mach numbers."""
    PM1 = P1 * M1 * M_complex(M1, k)**0.5
    P2 = PM1 / (M2 * M_complex(M2, k)**0.5)
    return P2


def P_total(P, M, k):
    """Calculate total pressure from static pressure."""
    return P * M_complex(M, k)**(k / (k - 1))


def P_crit(P, M, k):
    """Calculate critical(sonic) pressure for the given static pressure and Ma."""
    M_crit_comp = (k + 1) / (2 + (k - 1) * M**2)
    P_c = P * M / M_crit_comp**0.5
    return P_c


def _find_bracket_before_choke(to_solve, positive_x, choked_x, max_iter=80):
    """Find a residual bracket, or the limiting choked-flow point."""

    low = positive_x
    high = choked_x
    for _ in range(max_iter):
        mid = (low * high)**0.5
        try:
            y_mid = float(to_solve(mid))
        except ChokedFlow:
            high = mid
            continue

        if not isfinite(y_mid):
            high = mid
        elif y_mid == 0:
            return (mid, mid)
        elif y_mid < 0:
            return (low, mid)
        else:
            low = mid

    # A repeated endpoint is the sentinel used by m_dot_adiab for "no
    # subsonic pressure solution exists; return the sonic limiting flow."
    return (low, low)


def _bracket_adiabatic_m_dot(to_solve, lower=1e-15, upper=1e15, factor=2):
    """Find a mass-flow residual bracket or the choked limiting point."""

    positive_x = None
    x = lower
    while x <= upper:
        try:
            y = float(to_solve(x))
        except ChokedFlow as exc:
            if positive_x is None:
                raise
            bracket = _find_bracket_before_choke(to_solve, positive_x, x)
            return bracket

        if isfinite(y):
            if y == 0:
                return (x, x)
            if y > 0:
                positive_x = x
            elif positive_x is not None:
                return (positive_x, x)

        if x == upper:
            break
        x = min(x * factor, upper)

    raise HydraulicError(
        'Could not bracket adiabatic mass flow solution between '
        f'{lower:g} and {upper:g} kg/s.')


def dP_adiab(m_dot, fluid, pipe, state='total'):
    """Calculate pressure drop for isentropic flow given inlet conditions.

    For subsonic solutions, this is the pressure-drop counterpart to
    ``m_dot_adiab``. At the sonic limit, however, ``m_dot_adiab`` may return a
    limiting choked mass flow for an outlet pressure lower than the critical
    pressure. In that case, ``dP_adiab`` returns the pressure drop to the
    critical outlet pressure, not the larger pressure difference requested as
    backpressure in ``m_dot_adiab``.

    """
    if state == 'total':
        M = Mach_total(fluid, m_dot, pipe.area)
    elif state == 'static':
        v = velocity(fluid, m_dot, pipe.area)
        M = Mach(fluid, v)
    K_limit = K_lim(M, fluid.gamma)
    Re_ = Re(fluid, m_dot, pipe.ID, pipe.area)
    K_pipe = pipe.K(Re_)
    K_left = K_limit - K_pipe
    if K_left < 0:
        raise ChokedFlow(
            f'Flow is choked at K={float(K_limit):.3g} with given '
            f'K={float(K_pipe):.3g}. Reduce hydraulic resistance or'
            ' mass flow.')
    M_end = M_Klim(K_left, fluid.gamma)
    # TODO This assumes isentropic flow, i.e., no friction. For adiabatic flow only Ttotal will be constant.
    # See White 9.3 for details.
    P_static_end = P_from_M(fluid.P, M, M_end, fluid.gamma)
    return fluid.P - P_static_end


def m_dot_adiab(fluid, pipe, P_out=P_NTP, state='total'):
    """Calculate mass flow rate through piping for adiabatic compressible
    flow.

    ``P_out`` is treated as the requested downstream static pressure. If a
    subsonic solution exists, the returned mass flow satisfies that pressure:
    ``dP_adiab(m_dot, fluid, pipe, state)`` should match ``fluid.P - P_out``
    within solver tolerance.

    If ``P_out`` is below the critical outlet pressure for this inlet state and
    piping resistance, the flow is choked before the requested downstream
    pressure can be reached. The current behavior is to return the limiting
    sonic mass flow instead of raising ``ChokedFlow``. For that returned mass
    flow, ``dP_adiab`` gives the drop to the critical outlet pressure; it will
    be smaller than ``fluid.P - P_out``. Lowering ``P_out`` further therefore
    does not increase the returned mass flow.

    This means ``m_dot_adiab`` and ``dP_adiab`` are inverse operations only
    while the requested outlet pressure is above the choked-flow limit.

    Parameters
    ----------
    fluid : ThermState
        Inlet fluid conditions
    pipe : Pipe
    P_out : Quantity {length: -1, mass: 1, time: -2}
        Outlet pressure

    Returns
    -------
    Quantity {mass: 1, time: -1}
        Mass flow rate. When the requested outlet pressure is below the
        critical pressure, this is the limiting choked mass flow.
    """
    k = fluid.gamma
    P1 = fluid.P
    P2 = P_out
    if state not in ('total', 'static'):
        raise ValueError(f"State must be 'total' or 'static', got {state!r}.")
    if P1 < P2:
        raise HydraulicError(f'Input pressure less or equal to output: '
                             f'{P1.to(ureg.Pa):.3g}, {P2.to(ureg.Pa):.3g}')
    elif P1 == P2:
        return 0 * ureg.g/ureg.s

    def to_solve(m_dot_):
        m_dot = m_dot_ * ureg.kg / ureg.s
        if state == 'total':
            M1 = Mach_total(fluid, m_dot, pipe.area)
            P1_static = P1 / M_complex(M1, k)**(k / (k - 1))
        elif state == 'static':
            v = velocity(fluid, m_dot, pipe.area)
            M1 = Mach(fluid, v)
            P1_static = P1
        K_lim1 = K_lim(M1, k)
        Re_ = Re(fluid, m_dot, pipe.ID, pipe.area)
        K_pipe = pipe.K(Re_)
        K_lim2 = K_lim1 - K_pipe
        if K_lim2 < 0:
            raise ChokedFlow(
                f'Flow is choked at K={float(K_lim1):.3g} with given '
                f'K={float(K_pipe):.3g}. Reduce hydraulic resistance or '
                'increase outlet pressure.')
        M2 = M_Klim(K_lim2, k)
        P2_calc = P_from_M(P1_static, M1, M2, k)
        return (P2_calc - P2).m_as(ureg.Pa)

    bracket = _bracket_adiabatic_m_dot(to_solve)
    if bracket[0] == bracket[1]:
        return bracket[0] * ureg.kg / ureg.s
    solution = root_scalar(to_solve, bracket=bracket)
    m_dot = solution.root * ureg.kg / ureg.s
    return m_dot


def K_to_Cv(K, ID):
    """
    Calculate flow coefficient Cv based on resistance coefficient value K.
    Based on definition:
    Cv = Q*sqrt(rho/(d_P*rho_w))
    where Q - volumetric flow, rho - flow density
    rho_w - water density at 60 F
    d_P - pressure drop through the valve.
    [Cv] = gal/(min*(psi)**0.5)
    """
    A = pi * ID**2 / 4
    rho_w = 999 * ureg('kg/m**3')  # Water density at 60 F
    # TODO move density to global const (or use ThermState)
    # Based on Crane TP-410 p. 2-10 and Darcy equation:
    Cv = A * (2 / (K * rho_w))**0.5
    Cv.ito(ureg('gal/(min*(psi)**0.5)'))  # Convention accepted in the US
    return Cv


def Cv_to_K(Cv, ID):
    """
    Calculate resistance coefficient K based on flow coefficient value Cv.
    Based on definition:
    Cv = Q*sqrt(rho/(d_P*rho_w))
    where Q - volumetric flow, rho - flow density
    rho_w - water density at 60 F
    d_P - pressure drop through the valve.
    [Cv] = gal/(min*(psi)**0.5)
    """
    if isinstance(Cv, (int, float)):  # Check if dimensionless input
        Cv = Cv * ureg('gal/(min*(psi)**0.5)')  # Convention accepted in the US
    A = pi * ID**2 / 4
    rho_w = 999 * ureg('kg/m**3')  # Water density at 60 F
    # Based on Crane TP-410 p. 2-10 and Darcy equation:
    K = 2 * A**2 / (Cv**2 * rho_w)
    return K.to(ureg.dimensionless)


def beta(d1, d2):
    """
    Calculate beta = d/D for contraction or enlargement.
    """
    beta_ = min(d1, d2) / max(d1, d2)
    return float(beta_)


def velocity(fluid, m_dot, area):
    """Calculate velocity of fluid with given local parameters."""

    return m_dot / (area * fluid.Dmass)


def piping_stress(tube, P_diff, *, E, W, Y):
    """Calculate piping stress for given pressure and pipe material.

    Based on B31.3 304.1.

    Parameters
    ----------
    P_diff : ureg.Quantity {length: -1, mass: 1, time: -2}
        Differential internal pressure, absolute

    Returns
    -------
    ureg.Quantity {mass: 1, length: -1, time: -2}
        Piping stress
    """
    logger.warning('Deprecated.')
    P = P_diff
    D = tube.OD
    t = tube.wall - tube.c
    S = P / (E * W) * (D / (2 * t) - Y)
    return S.to(ureg.psi)


def pressure_design_thick(tube, P_diff, I=1, *, S, E, W, Y):
    """Deprecated wrapper for :func:`pressure_req_thick`."""

    logger.warning('Deprecated, use pressure_req_thick function instead.')
    return pressure_req_thick(tube, P_diff, I, S=S, E=E, W=W, Y=Y)


def pressure_req_thick(tube, P_diff, I=1, *, S, E, W, Y):
    """
    Calculate minimum required thickness for given pressure and tube and material
    based on B31.3 304.1.

    Parameters
    ----------
    tube : Tube
    P_diff : ureg.Quantity {length: -1, mass: 1, time: -2}
        Differential internal pressure.
    I : float, optional
       Pipe bend coefficient per 304.2.1; for a straight pipe equals 1.
    S : ureg.Quantity {length: -1, mass: 1, time: -2}
        Stress value for material from Table A-1A/A-1B.
    E : float
        Quality factor from Table A-1A/A-1B.
    W : float
        Weld joint strength reduction factor in accordance with 302.3.5(e).
    Y : float
        Coefficient from Table 304.1.1.

    Returns
    -------
    ureg.Quantity {length: 1}
        Minimum required wall thickness.

    Notes
    -----
    The formula for calculating the required thickness is:

    .. math:: t_m = \\frac{P D}{2 (S E W/I + P Y)} + c

    where:
      - `t` is the minimum required wall thickness,
      - `P` is the differential internal pressure,
      - `D` is the outside diameter of the tube,
      - `S` is the allowable stress of the material,
      - `E` is the quality factor,
      - `W` is the weld joint strength reduction factor,
      - `I` is the pipe bend coefficient.
      - `Y` is the coefficient from Table 304.1.1.

    If the calculated thickness `t` is greater than or equal to `D/6` or if
    `P/(S E)` is greater than 0.385, the design thickness must be calculated
    in accordance with B31.3 304.1.2 (b).

    Examples
    --------
    >>> import CryoToolBox as ctb
    >>> u = ctb.ureg
    >>> tube = ctb.piping.Tube(4*u.inch, wall=0.065*u.inch, c=0.125*u.inch)
    >>> P_diff = 200 * u.psi
    >>> S = 20000 * u.psi
    >>> E = 0.85
    >>> W = 1.0
    >>> Y = 0.4
    >>> pressure_req_thick(tube, P_diff, 1, S=S, E=E, W=W, Y=Y)
    <Quantity(0.14841920..., 'inch')>
    """
    D = tube.OD
    P = P_diff.to_base_units()
    t = P * D / (2 * (S * E * W / I + P * Y))
    if (t >= D / 6) or (P / (S * E)) > 0.385:
        logger.error('Calculate design thickness in accordance \
        with B31.3 304.1.2 (b)')
        return None
    tm = t + tube.c
    return tm.to(ureg.inch)


def I_intrados(R1, D):
    """Calculate coefficient I at the intrados of a bend per B31.3 304.2.1 (3d).

    Parameters
    ----------
    R1 : float
        bend radius of a pipe bend
    D : ureg.Quantity {length: 1}
        Outside diameter of a pipe

    Returns
    -------
    float
    """

    I = (4 * (R1 / D) - 1) / (4 * (R1 / D) - 2)
    return I


def I_extrados(R1, D):
    """Calculate coefficient I at the extrados of a bend per B31.3 304.2.1 (3e).

    Parameters
    ----------
    R1 : float
        bend radius of a pipe bend
    D : ureg.Quantity {length: 1}
        Outside diameter of a pipe

    Returns
    -------
    float
    """

    I = (4 * (R1 / D) + 1) / (4 * (R1 / D) + 2)
    return I


def pressure_rating(tube, *, S, E, W, Y):
    """Calculate internal pressure rating.

    Based on B31.3 304.1.

    Returns
    -------
    ureg.Quantity {length: 1}
        Minimum required wall thickness.
    """
    D = tube.OD
    t = tube.T - tube.c
    P = 2 * t * S * E * W / (D - 2 * Y * t)
    return P.to(ureg.psi)


def calculate_branch_reinforcement(header,
                                   branch,
                                   P_diff,
                                   beta=Q_('90 deg'),
                                   Tr=Q_('0 in'),
                                   Lr=Q_('0 in'),
                                   d1=None,
                                   *,
                                   S,
                                   E,
                                   W,
                                   Y):
    """Calculate reinforcement and available area for given branch pipe and
    reinforcing ring thickness, Tr.

    Parameters
    ----------
    header : Pipe
        Header pipe/tube
    branch : Pipe
        Branch pipe/tube
    P_diff : ureg.Quantity {length: -1, mass: 1, time: -2}
        Differential internal pressure in pipe and branch
    beta : ureg.Quantity {dimensionless}
        Smaller angle between axes of branch and run
    d1 : ureg.Quantity {length: 1}
        Effective length removed from pipe at branch (opening for branch)
    Tr : ureg.Quantity {length: 1}
        Minimum thickness of reinforcing ring
    Lr : ureg.Quantity {length: 1}
        Length of reinforcing ring along the run pipe.

    Returns
    -------
    None

    """
    # B31.3 has no specification which allowance to use
    # Using header allowance for header
    # and branch allowance for branch
    Dh = header.OD
    Th = header.T
    tmh = pressure_req_thick(header, P_diff, S=S, E=E, W=W, Y=Y)
    c = header.c
    th = tmh - c
    result = _reinforcement_area(P_diff, Dh, Th, th, c, branch, beta, Tr, Lr,
                                 d1, S, E, W, Y)
    return result


def _reinforcement_area(P_diff, Dh, Th, th, c, branch, beta, Tr, Lr, d1, S, E,
                        W, Y):
    Db = branch.OD
    Tb = branch.T
    tmb = pressure_req_thick(branch, P_diff, S=S, E=E, W=W, Y=Y)
    C = branch.c
    tb = tmb - C
    if d1 is None:
        d1 = (Db - 2 * (Tb - C)) / sin(beta)
    d2 = _half_width(d1, Th, c, Tb, C, Dh)
    A1 = th * d1 * (2 - sin(beta))
    A2 = (2 * d2 - d1) * (Th - th - c)
    L4 = min(2.5 * (Th - c), 2.5 * (Tb - C) + Tr)
    A3 = 2 * L4 * (Tb - tb - C) / sin(beta)
    # TODO Add handling of different allowable stresses for header and branch
    # A_3 = 2 * L_4 * (T_b-t_b-c)/sin(beta) * branch.S / header.S
    # TODO Add reinforcement area due to welds
    A4 = Tr * (Lr - Db / sin(beta))
    return ReinforcementAreaResult(A1, A2, A3, A4, d2, A2 + A3 + A4 > A1)


def _half_width(d1, Th, c, Tb, C, Dh):
    """
    Calculate 'half width' of reinforcement zone per B31.3 304.3.3.
    """
    d2_a = (Tb - C) + (Th - c) + d1 / 2
    return min(max(d1, d2_a), Dh)


def calculate_closure_reinforcement(Tp,
                                    tp,
                                    c,
                                    branch,
                                    P_diff,
                                    beta=Q_('90 deg'),
                                    Tr=Q_('0 in'),
                                    Lr=Q_('0 in'),
                                    d1=None,
                                    *,
                                    S,
                                    E,
                                    W,
                                    Y):
    """

    Tp : ureg.Quantity {length: 1}
        Plate thickness measured or minimum in accordance with purchase specification.
    tp : ureg.Quantity {length: 1}
        Pressure design thickness of the plate.
    """
    result = _reinforcement_area(P_diff,
                                 float('inf') * ureg.m, Tp, tp, c, branch,
                                 beta, Tr, Lr, d1, S, E, W, Y)
    return result




def volume(piping):
    """Calculate volume inside piping."""
    result = []
    pipe_type = (Pipe, CorrugatedPipe, Tube, Annulus, Elbow)
    # TODO remove elbows and tees after merge
    for pipe in piping:
        if isinstance(pipe, pipe_type):
            result.append((str(pipe), f'{pipe.L.to(ureg.ft).magnitude:.3g}',
                           f'{pipe.volume.to(ureg.ft**3).magnitude:.3g}'))
    return result


def piping_stored_energy(fluid, piping):
    """Calculate stored energy of the piping.

    Uses 8 diameters rule as per ASME PCC-2 2018 501-IV-3 (a)."""
    volume = 0 * ureg.m**3
    for tube in piping:
        # Smaller of 8*ID and actual length
        length = min(tube.L, 8 * tube.ID)
        area = circle_area(tube.ID)
        volume = max(volume, area * length)
    return stored_energy(fluid, volume)


def Cv_to_Kv(Cv):
    """
    Convert Cv (flow coefficient in US units) to Kv (flow coefficient in metric units).

    Parameters
    ----------
    Cv : float
        Flow coefficient expressed in US units gal/(min*psi**0.5).

    Returns
    -------
    float
        Flow coefficient expressed in metric units (m³/(h*bar**0.5)).
    """
    Cv *= ureg.gal / (ureg.min * ureg.psi**0.5)
    return Cv.m_as(ureg.m**3 / (ureg.h * ureg.bar**0.5))


def Kv_to_Cv(Kv):
    """
    Convert Kv (flow coefficient in metric units) to Cv (flow coefficient in US units).

    Parameters
    ----------
    Kv : float
        Flow coefficient expressed in metric units (m³/(h*bar**0.5)).

    Returns
    -------
    float
        Flow coefficient expressed in US units (gal/(min*psi**0.5)).
    """
    Kv *= ureg.m**3 / (ureg.h * ureg.bar**0.5)
    return Kv.m_as(ureg.gal / (ureg.min * ureg.psi**0.5))


# TODO new, needs review, needs to be expanded, needs to be moved into a separate file
DN_NPS = {
    6: 1 / 8,
    8: 1 / 4,
    10: 3 / 8,
    15: 1 / 2,
    20: 3 / 4,
    25: 1,
    32: 1 + 1 / 4,
    40: 1 + 1 / 2,
    50: 2,
    65: 2 + 1 / 2,
    80: 3,
    90: 3.5,
    100: 4,
    150: 6,
    200: 8,
    250: 10,
    300: 12,
    350: 14,
    400: 16,
    450: 18,
    500: 20,
    600: 24,
    700: 28,
    800: 32,
    900: 36,
    1000: 40,
    1200: 48,
}
NPS_DN = {}
for k, v in DN_NPS.items():
    NPS_DN[v] = k


# TODO new, needs review
def NPS_to_DN(NPS_size):
    """Convert NPS pipe size to DN."""
    if isinstance(NPS_size, ctb.Q_):
        NPS_size = NPS_size.m_as(u.inch)  # Converting size to number
    return NPS_DN.get(NPS_size)


# TODO new, needs review
def DN_to_NPS(DN_size):
    """Convert DN size to NPS."""
    if isinstance(DN_size, ctb.Q_):
        DN_size = DN_size.m_as(u.mm)  # Converting size to number
    return DN_NPS.get(DN_size)
