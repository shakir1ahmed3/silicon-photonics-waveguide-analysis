"""Group index and related quantities from sampled n_eff(lambda) data."""

from __future__ import annotations

import numpy as np

__all__ = ["NeffFit", "fit_neff", "group_index"]


class NeffFit:
    """Polynomial fit of n_eff versus wavelength (um), with analytic derivatives."""

    def __init__(self, wavelength, neff, degree: int = 3):
        wavelength = np.asarray(wavelength, dtype=float)
        neff = np.asarray(neff, dtype=float)
        if wavelength.size <= degree:
            raise ValueError("need more samples than the polynomial degree")
        self.center = float(wavelength.mean())
        self.poly = np.polynomial.Polynomial.fit(wavelength - self.center, neff, degree)
        self.residual_rms = float(np.sqrt(np.mean((self(wavelength) - neff) ** 2)))

    def __call__(self, wavelength):
        return self.poly(np.asarray(wavelength, dtype=float) - self.center)

    def slope(self, wavelength):
        """d n_eff / d lambda, in 1/um."""
        return self.poly.deriv(1)(np.asarray(wavelength, dtype=float) - self.center)

    def group_index(self, wavelength):
        """n_g = n_eff - lambda * d n_eff / d lambda."""
        wavelength = np.asarray(wavelength, dtype=float)
        return self(wavelength) - wavelength * self.slope(wavelength)


def fit_neff(wavelength, neff, degree: int = 3) -> NeffFit:
    return NeffFit(wavelength, neff, degree)


def group_index(wavelength, neff, degree: int = 3):
    """Group index at the sample wavelengths, via a smooth polynomial fit."""
    return fit_neff(wavelength, neff, degree).group_index(wavelength)
