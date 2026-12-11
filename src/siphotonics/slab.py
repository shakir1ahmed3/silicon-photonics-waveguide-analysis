"""Analytical TE/TM modes of an asymmetric three-layer slab waveguide.

Geometry (x is normal to the slab, z is the propagation direction)::

        x > 0        top cladding   n_top
     -h < x < 0      core           n_core
        x < -h       substrate      n_sub

All lengths are in micrometres. The mode condition is solved in its
pole-free "phase" form

    k_x h = m*pi + atan(r_t * gamma_t / k_x) + atan(r_s * gamma_s / k_x)

with r = 1 for TE and r = (n_core / n_clad)**2 for TM. It is algebraically
identical to the textbook ``tan(k_x h) = ...`` form, but it has no poles, so
every sign change is a genuine root and the mode order m is explicit.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

__all__ = [
    "SlabWaveguide",
    "SlabMode",
    "solve_modes",
    "tan_form_terms",
    "naive_sign_change_roots",
    "field_profile",
    "cutoff_thickness",
]

_POLS = ("TE", "TM")


@dataclass(frozen=True)
class SlabWaveguide:
    """Asymmetric slab. ``thickness`` and ``wavelength`` in micrometres."""

    thickness: float
    n_core: float
    n_top: float
    n_sub: float
    wavelength: float = 1.55

    def __post_init__(self) -> None:
        if not (self.n_core > max(self.n_top, self.n_sub)):
            raise ValueError("core index must exceed both cladding indices")
        if self.thickness <= 0 or self.wavelength <= 0:
            raise ValueError("thickness and wavelength must be positive")

    @property
    def k0(self) -> float:
        return 2.0 * np.pi / self.wavelength

    @property
    def n_clad_max(self) -> float:
        return max(self.n_top, self.n_sub)

    def ratios(self, pol: str) -> tuple[float, float]:
        """Boundary-condition weights (r_t, r_s): 1 for TE, eps_core/eps_clad for TM."""
        pol = _check_pol(pol)
        if pol == "TE":
            return 1.0, 1.0
        return (self.n_core / self.n_top) ** 2, (self.n_core / self.n_sub) ** 2

    def transverse(self, neff):
        """Return (k_x, gamma_t, gamma_s) in 1/um for a given effective index."""
        k0 = self.k0
        neff = np.asarray(neff, dtype=float)
        kx = k0 * np.sqrt(self.n_core**2 - neff**2)
        gt = k0 * np.sqrt(neff**2 - self.n_top**2)
        gs = k0 * np.sqrt(neff**2 - self.n_sub**2)
        return kx, gt, gs


@dataclass(frozen=True)
class SlabMode:
    pol: str
    order: int
    neff: float
    beta: float  # rad/um

    @property
    def name(self) -> str:
        return f"{self.pol}{self.order}"


def _check_pol(pol: str) -> str:
    pol = pol.upper()
    if pol not in _POLS:
        raise ValueError(f"pol must be one of {_POLS}, got {pol!r}")
    return pol


def _phase_residual(neff: float, wg: SlabWaveguide, order: int, pol: str) -> float:
    kx, gt, gs = wg.transverse(neff)
    rt, rs = wg.ratios(pol)
    return float(
        kx * wg.thickness
        - order * np.pi
        - np.arctan(rt * gt / kx)
        - np.arctan(rs * gs / kx)
    )


def solve_modes(wg: SlabWaveguide, pol: str = "TE", max_order: int = 20) -> list[SlabMode]:
    """All guided modes of one polarisation, ordered TE0/TM0 first.

    The residual decreases monotonically in n_eff on (n_clad_max, n_core), so a
    mode of order m exists iff the residual changes sign across that interval.
    """
    pol = _check_pol(pol)
    span = wg.n_core - wg.n_clad_max
    lo = wg.n_clad_max + 1e-9 * span
    hi = wg.n_core - 1e-9 * span
    modes: list[SlabMode] = []
    for m in range(max_order + 1):
        f_lo = _phase_residual(lo, wg, m, pol)
        f_hi = _phase_residual(hi, wg, m, pol)
        if f_lo * f_hi > 0:  # below cut-off; higher orders are too
            break
        neff = brentq(_phase_residual, lo, hi, args=(wg, m, pol), xtol=1e-15, rtol=1e-15)
        modes.append(SlabMode(pol, m, neff, neff * wg.k0))
    return modes


def tan_form_terms(wg: SlabWaveguide, neff, pol: str = "TM"):
    """LHS = tan(k_x h) and RHS of the textbook characteristic equation.

    Useful for the graphical solution. Both sides have poles, so do **not**
    find roots by looking for sign changes of LHS - RHS (see
    :func:`naive_sign_change_roots`).
    """
    kx, gt, gs = wg.transverse(neff)
    rt, rs = wg.ratios(pol)
    p, q = rt * gt, rs * gs
    lhs = np.tan(kx * wg.thickness)
    with np.errstate(divide="ignore", invalid="ignore"):
        rhs = ((p + q) / kx) / (1.0 - p * q / kx**2)
    return lhs, rhs


def naive_sign_change_roots(wg: SlabWaveguide, pol: str = "TM", n_samples: int = 6000):
    """Reproduce the common mistake: every sign change of tan-LHS minus RHS.

    Returns the n_eff values where LHS - RHS changes sign. Sign changes across
    a pole of either side are not modes; compare with :func:`solve_modes`.
    """
    neff = np.linspace(wg.n_clad_max * 1.001, wg.n_core * 0.999, n_samples)
    lhs, rhs = tan_form_terms(wg, neff, pol)
    f = lhs - rhs
    ok = np.abs(lhs) < 50
    neff, f = neff[ok], f[ok]
    idx = np.nonzero(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
    return 0.5 * (neff[idx] + neff[idx + 1])


def field_profile(wg: SlabWaveguide, mode: SlabMode, x):
    """Principal transverse field (E_y for TE, H_y for TM), peak-normalised.

    ``x`` in micrometres, with the core occupying -h < x < 0.
    """
    x = np.asarray(x, dtype=float)
    kx, gt, gs = wg.transverse(mode.neff)
    rt, _ = wg.ratios(mode.pol)
    h = wg.thickness
    # Core field B cos(kx x) + C sin(kx x) with B = 1, from the x = 0 conditions.
    c = -rt * gt / kx
    core_at_minus_h = np.cos(kx * h) - c * np.sin(kx * h)
    f = np.where(
        x >= 0,
        np.exp(-gt * x),
        np.where(
            x >= -h,
            np.cos(kx * x) + c * np.sin(kx * x),
            core_at_minus_h * np.exp(gs * (x + h)),
        ),
    )
    return f / np.max(np.abs(f))


def cutoff_thickness(order: int, n_core: float, n_top: float, n_sub: float,
                     wavelength: float = 1.55, pol: str = "TE") -> float:
    """Core thickness (um) at which mode ``order`` reaches cut-off (n_eff = n_sub).

    Assumes n_sub >= n_top, the usual SOI case.
    """
    pol = _check_pol(pol)
    if n_sub < n_top:
        raise ValueError("expects n_sub >= n_top")
    k0 = 2.0 * np.pi / wavelength
    na = np.sqrt(n_core**2 - n_sub**2)
    rt = 1.0 if pol == "TE" else (n_core / n_top) ** 2
    phase = order * np.pi + np.arctan(rt * np.sqrt(n_sub**2 - n_top**2) / na)
    return float(phase / (k0 * na))
