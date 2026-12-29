"""Reusable geometry helpers for CryoToolBox.

These functions are intentionally small and unit-aware. They are most useful
when the same geometric relationship appears in several engineering
calculations and keeping the formula in one place improves readability and
consistency.
"""
from math import pi


def circle_area(D):
    """Calculate the area of a circle from its diameter.

    Parameters
    ----------
    D : ureg.Quantity {length: 1}
        The diameter of the circle.

    Returns
    -------
    ureg.Quantity {length: 2}
        The area of the circle.

    Notes
    -----
    The formula for calculating the area of a circle is:

    .. math:: A = \\frac{\\pi D^2}{4}

    where:
      - `A` is the area of the circle,
      - `D` is the diameter of the circle,
      - `pi` is a mathematical constant, approximately 3.14159.

    Examples
    --------
    >>> print(f'{circle_area(4 * ureg.meter):.4f}')
    12.5664 meter ** 2

    >>> print(f'{circle_area(2.5 * ureg.inch):.4f}')
    4.9087 inch ** 2

    """
    return pi * D**2 / 4


def cylinder_volume(D, H):
    """Calculate the volume of a cylinder from its diameter and height.

    Parameters
    ----------
    D : ureg.Quantity {length: 1}
        The diameter of the cylinder.
    H : ureg.Quantity {length: 1}
        The height of the cylinder.

    Returns
    -------
    ureg.Quantity {length: 3}
        The volume enclosed by the cylinder.

    Notes
    -----
    The formula for calculating the volume of a cylinder is:

    .. math:: V = \\frac{\\pi D^2 H}{4}

    where:
      - `V` is the volume of the cylinder,
      - `D` is the diameter of the cylinder,
      - `H` is the height of the cylinder,
      - `pi` is a mathematical constant, approximately 3.14159.

    Examples
    --------
    >>> print(f'{cylinder_volume(4 * ureg.meter, 6 * ureg.meter):.4f}')
    75.3982 meter ** 3

    >>> print(f'{cylinder_volume(2.5 * ureg.inch, 8 * ureg.inch):.4f}')
    39.2699 inch ** 3

    """
    return pi * D**2 * H / 4
