"""Double Compton coefficients, redistribution and electron energy exchange."""

from .direct import KernelPoint, kernel
from ._core import (
    Coefficients, H_DC_Tz, MixingMatrix, Response, __version__, coefficients, y_cutoff,
)


def H_DC(y, theta_gamma):
    """Thermal double Compton emissivity for a scalar or 1D frequency grid."""
    return coefficients(y, theta_gamma).H_DC


def a_e(y, theta_gamma):
    """Mean electron energy loss in units of the softer photon energy."""
    return coefficients(y, theta_gamma).a_e


def ae_over_theta(y, theta_gamma):
    """Return a_e/theta_gamma, including its finite cold limit."""
    return coefficients(y, theta_gamma).ae_over_theta
