"""Directional-coupler relations from supermode theory (lossless, synchronous)."""

from __future__ import annotations

import numpy as np

__all__ = ["coupling_length", "coupling_coefficient", "cross_power", "fit_gap_dependence"]


def coupling_length(n_even, n_odd, wavelength: float = 1.55):
    """Length for full power transfer, L_c = lambda / (2 (n_even - n_odd)), in um."""
    return wavelength / (2.0 * (np.asarray(n_even) - np.asarray(n_odd)))


def coupling_coefficient(n_even, n_odd, wavelength: float = 1.55):
    """kappa = pi (n_even - n_odd) / lambda = pi / (2 L_c), in rad/um."""
    return np.pi * (np.asarray(n_even) - np.asarray(n_odd)) / wavelength


def cross_power(z, l_c):
    """Fraction of power in the cross waveguide after length z: sin^2(pi z / (2 L_c))."""
    return np.sin(0.5 * np.pi * np.asarray(z, dtype=float) / l_c) ** 2


def fit_gap_dependence(gap, l_c):
    """Fit L_c(g) = L0 * exp(g / g0), the expected evanescent-overlap scaling.

    Returns (L0 in um, g0 in um). g0 is the 1/e decay length of the coupling.
    """
    gap = np.asarray(gap, dtype=float)
    slope, intercept = np.polyfit(gap, np.log(np.asarray(l_c, dtype=float)), 1)
    return float(np.exp(intercept)), float(1.0 / slope)
