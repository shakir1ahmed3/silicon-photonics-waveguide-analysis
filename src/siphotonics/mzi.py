"""Unbalanced Mach-Zehnder interferometer (MZI) refractive-index sensor.

One arm (length L) is exposed to the analyte, the other is the reference.
The phase difference between the arms is

    phi(lambda) = 2*pi*L*dn(lambda)/lambda,   dn = n_eff,sense - n_eff,ref

and the normalised output is T = (1 + cos(phi)) / 2.

Lengths and wavelengths are in micrometres; refractive-index changes are in
RIU (refractive index units).
"""

from __future__ import annotations

from typing import Callable

import numpy as np

__all__ = [
    "phase",
    "transmission",
    "waveguide_sensitivity",
    "phase_sensitivity",
    "intensity_sensitivity",
    "quadrature_wavelengths",
    "fsr",
    "spectral_sensitivity",
    "limit_of_detection",
]

IndexLike = float | np.ndarray | Callable[[np.ndarray], np.ndarray]


def _eval(dn: IndexLike, wavelength):
    return dn(wavelength) if callable(dn) else dn


def phase(wavelength, dn: IndexLike, length: float):
    """Arm phase difference (rad). ``dn`` may be a constant or a function of wavelength."""
    wavelength = np.asarray(wavelength, dtype=float)
    return 2.0 * np.pi * length * _eval(dn, wavelength) / wavelength


def transmission(wavelength, dn: IndexLike, length: float, i0: float = 1.0):
    """Normalised MZI output I/I0 = (1 + cos(phi)) / 2 (lossless, 50:50 splitters)."""
    return 0.5 * i0 * (1.0 + np.cos(phase(wavelength, dn, length)))


def waveguide_sensitivity(neff_1: float, neff_2: float, n_clad_1: float, n_clad_2: float) -> float:
    """S_wg = d n_eff / d n_clad, from a finite difference of two claddings."""
    return (neff_2 - neff_1) / (n_clad_2 - n_clad_1)


def phase_sensitivity(wavelength, length: float, s_wg: float):
    """d(phi)/d(n_clad) in rad/RIU."""
    return 2.0 * np.pi * length * s_wg / np.asarray(wavelength, dtype=float)


def intensity_sensitivity(wavelength, dn: IndexLike, length: float, s_wg: float, i0: float = 1.0):
    """S_I = dI/dn_clad = -(I0/2) sin(phi) * 2*pi*L*S_wg/lambda, in 1/RIU.

    |S_I| is largest at the quadrature points phi = (2m+1)*pi/2, i.e. where the
    transmission is 1/2, not where it peaks.
    """
    return -0.5 * i0 * np.sin(phase(wavelength, dn, length)) * phase_sensitivity(wavelength, length, s_wg)


def quadrature_wavelengths(dn: float, length: float, lam_min: float, lam_max: float):
    """Wavelengths in [lam_min, lam_max] where phi = (2m+1)*pi/2 (constant ``dn``).

    phi = 2*pi*L*dn/lambda = (2m+1)*pi/2  =>  lambda_m = 4*L*dn / (2m+1).
    Returns (wavelengths, sign of dT/dn_clad) so callers can pick a slope.
    """
    a = 4.0 * length * abs(dn)
    m_lo = int(np.ceil((a / lam_max - 1.0) / 2.0))
    m_hi = int(np.floor((a / lam_min - 1.0) / 2.0))
    m = np.arange(m_lo, m_hi + 1)
    lam = a / (2 * m + 1)
    lam = np.sort(lam[(lam >= lam_min) & (lam <= lam_max)])
    slope_sign = -np.sign(np.sin(phase(lam, dn, length)))
    return lam, slope_sign


def fsr(wavelength, dn_group: float, length: float):
    """Free spectral range (um): lambda^2 / (L * |dn_g|).

    ``dn_group`` is the *group*-index difference between the arms. Using the
    phase-index difference instead is only valid when dn does not depend on
    wavelength.
    """
    wavelength = np.asarray(wavelength, dtype=float)
    return wavelength**2 / (length * abs(dn_group))


def spectral_sensitivity(wavelength, s_wg: float, dn_group: float):
    """Fringe shift per unit cladding index, d(lambda)/d(n_clad) = lambda*S_wg/dn_g (um/RIU)."""
    return np.asarray(wavelength, dtype=float) * s_wg / dn_group


def limit_of_detection(wavelength, length: float, s_wg: float, phase_resolution: float = 1e-3):
    """Smallest detectable cladding-index change (RIU) for a given phase resolution (rad)."""
    return phase_resolution / np.abs(phase_sensitivity(wavelength, length, s_wg))
