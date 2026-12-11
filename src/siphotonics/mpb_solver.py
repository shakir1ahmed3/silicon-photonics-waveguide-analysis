"""Eigenmodes of SOI strip waveguides and directional couplers with MIT MPB.

The cross-section lies in the x-y plane and light propagates along z.
Lengths are in micrometres, so the MPB frequency is omega = 1 / wavelength
and n_eff = k / omega.

Meep/MPB is only needed for this module. It runs on Linux/macOS or WSL::

    conda env create -f environment.yml
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field, replace

import numpy as np

__all__ = ["StripWaveguide", "Mode", "solve_modes", "trapezoid_vertices"]

# numpy on WSL1 warns about long double support on import; it is harmless here.
warnings.filterwarnings("ignore", message=r"Signature .* does not match any known type")


def _meep():
    try:
        import meep as mp
        from meep import mpb
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ImportError(
            "siphotonics.mpb_solver needs Meep/MPB (Linux, macOS or WSL). "
            "Create the environment with `conda env create -f environment.yml`."
        ) from exc
    try:
        mp.verbosity(0)
        mpb.verbosity(0)
    except Exception:  # pragma: no cover - older Meep versions
        pass
    return mp, mpb


@dataclass(frozen=True)
class StripWaveguide:
    """Si strip on a buried-oxide (BOX) layer, optionally a two-guide coupler.

    ``width`` is the base width. With ``sidewall_angle`` < 90 deg the top is
    narrower by 2 * height / tan(angle). ``gap`` (if given) is the base-to-base
    spacing of two identical strips, which makes this a directional coupler.
    """

    width: float = 0.60
    height: float = 0.22
    sidewall_angle: float = 90.0
    n_core: float = 3.476
    n_box: float = 1.444
    n_clad: float = 1.0
    box: float = 2.0
    gap: float | None = None

    def __post_init__(self) -> None:
        if not 0 < self.sidewall_angle <= 90:
            raise ValueError("sidewall_angle must be in (0, 90] degrees")
        if self.top_width <= 0:
            raise ValueError("sidewalls meet below the top surface; increase width or angle")

    @property
    def inset(self) -> float:
        """Horizontal inset of each sidewall over the full height (um)."""
        return self.height / math.tan(math.radians(self.sidewall_angle))

    @property
    def top_width(self) -> float:
        return self.width - 2.0 * self.inset

    @property
    def centers(self) -> tuple[float, ...]:
        if self.gap is None:
            return (0.0,)
        offset = 0.5 * (self.gap + self.width)
        return (-offset, offset)

    def with_(self, **changes) -> "StripWaveguide":
        return replace(self, **changes)


def trapezoid_vertices(center_x: float, wg: StripWaveguide) -> list[tuple[float, float]]:
    """Core corners (x, y), base on the BOX at y = -height/2."""
    w, h, d = wg.width, wg.height, wg.inset
    return [
        (center_x - w / 2, -h / 2),
        (center_x + w / 2, -h / 2),
        (center_x + w / 2 - d, h / 2),
        (center_x - w / 2 + d, h / 2),
    ]


@dataclass
class Mode:
    band: int
    neff: float
    ng: float
    pol: str  # "TE" (E_x dominant) or "TM" (E_y dominant)
    fractions: tuple[float, float, float]  # share of |E|^2 in E_x, E_y, E_z
    core_fraction: float  # share of electric energy (eps |E|^2) inside Si
    clad_fraction: float  # share of electric energy in the top cladding
    fields: dict = field(default_factory=dict, repr=False)

    @property
    def te_fraction(self) -> float:
        ex, ey, _ = self.fractions
        return ex / (ex + ey)


def _default_cell(wg: StripWaveguide) -> tuple[float, float]:
    span = wg.width if wg.gap is None else 2 * wg.width + wg.gap
    return (round(span + 3.4, 1), 4.0)


def _build(wg: StripWaveguide, mp):
    si = mp.Medium(index=wg.n_core)
    geometry = [
        mp.Block(
            size=mp.Vector3(mp.inf, wg.box, mp.inf),
            center=mp.Vector3(0, -wg.height / 2 - wg.box / 2),
            material=mp.Medium(index=wg.n_box),
        )
    ]
    for cx in wg.centers:
        geometry.append(
            # Finite height on purpose: with height=mp.inf MPB skips sub-pixel
            # smoothing for prisms and n_eff converges erratically with resolution.
            mp.Prism(
                vertices=[mp.Vector3(x, y) for x, y in trapezoid_vertices(cx, wg)],
                height=10.0,
                axis=mp.Vector3(0, 0, 1),
                center=mp.Vector3(cx, 0, 0),
                material=si,
            )
        )
    return geometry


def _centered(arr: np.ndarray, eps: np.ndarray, cell, wg: StripWaveguide) -> np.ndarray:
    """Return ``arr`` with index 0 at the cell corner (-sx/2, -sy/2).

    MPB arrays may start at the origin rather than the corner. The BOX fills
    the lower part of the cell, so check which way round it is.
    """
    ny = eps.shape[1]
    rows = slice(int(0.05 * ny), int(0.15 * ny))
    box_low = eps[:, rows].mean() > 0.5 * (1.0 + wg.n_box**2)
    if box_low:
        return arr
    return np.fft.fftshift(arr, axes=(0, 1))


def solve_modes(
    wg: StripWaveguide,
    wavelength: float = 1.55,
    num_bands: int = 2,
    resolution: int = 64,
    cell: tuple[float, float] | None = None,
    keep_fields: bool = False,
    tol: float = 1e-7,
) -> list[Mode]:
    """Guided modes (n_eff > n_box) at fixed wavelength, highest n_eff first.

    Bands are found together with MPB's ``find_k`` and no symmetry
    constraint, then classified by which transverse E component dominates.
    """
    mp, mpb = _meep()
    cell = cell or _default_cell(wg)
    omega = 1.0 / wavelength
    n_floor = max(wg.n_box, wg.n_clad)

    geometry = _build(wg, mp)

    k_guess = 0.5 * (n_floor + wg.n_core) * omega

    # Search bands 1..n together, with the solver holding exactly n bands.
    # - Solving a band on its own is unreliable when the next band is nearly
    #   degenerate (coupler supermodes at large gaps): the eigenvector mixes them.
    # - Holding more bands than find_k searches leaves duplicate eigenvectors,
    #   and the fields from the next solve_kpoint are wrong.
    # If band n has no guided solution, find_k fails and we retry with n - 1.
    def solver(bands: int):
        return mpb.ModeSolver(
            geometry_lattice=mp.Lattice(size=mp.Vector3(cell[0], cell[1], 0)),
            geometry=geometry,
            default_material=mp.Medium(index=wg.n_clad),
            resolution=resolution,
            num_bands=bands,
            tolerance=tol,
        )

    ks: list[float] = []
    n = num_bands
    while n >= 1:
        ms = solver(n)
        try:
            ks = list(ms.find_k(
                mp.NO_PARITY, omega, 1, n, mp.Vector3(0, 0, 1),
                tol, k_guess, n_floor * omega, wg.n_core * omega,
            ))
            break
        except Exception:  # band n not guided in range
            n -= 1

    modes: list[Mode] = []
    for band, k in enumerate(ks, start=1):
        neff = k / omega
        if neff <= n_floor * (1 + 1e-6):
            break
        # Fields from a fresh solver holding all n bands: after find_k the
        # eigenvectors it leaves behind can be stale, and solving one band alone
        # converges poorly when its partner (e.g. odd supermode) is nearly degenerate.
        ms = solver(len(ks))
        ms.init_params(mp.NO_PARITY, True)  # random starting fields
        ms.solve_kpoint(mp.Vector3(0, 0, k))
        # n_eff comes from find_k. The field solve only feeds the diagnostics
        # (polarisation, confinement), so a small mismatch here, which happens
        # for nearly degenerate supermodes, is reported rather than fatal.
        freq_error = abs(ms.freqs[band - 1] - omega) / omega
        if freq_error > 1e-3:
            raise RuntimeError(f"band {band}: field solve frequency {ms.freqs[band - 1]:.6f} "
                               f"far from target {omega:.6f}")
        if freq_error > 1e-4:
            warnings.warn(f"band {band}: field solve frequency off by {freq_error:.1e} (relative); "
                          "n_eff is unaffected, field diagnostics are approximate")
        vg = ms.compute_group_velocity_component(mp.Vector3(0, 0, 1))[band - 1]

        eps = np.squeeze(ms.get_epsilon())
        e = np.squeeze(ms.get_efield(band, bloch_phase=False))
        e2 = np.abs(e) ** 2
        # Polarisation split from |E|^2 (unweighted), confinement from eps*|E|^2.
        fractions = tuple(float(e2[..., i].sum() / e2.sum()) for i in range(3))
        dens = eps[..., None] * e2
        total = dens.sum()

        eps_c = _centered(eps, eps, cell, wg)
        dens_c = _centered(dens.sum(axis=-1), eps, cell, wg)
        nx, ny = eps_c.shape
        x = (np.arange(nx) + 0.5) / nx * cell[0] - cell[0] / 2
        y = (np.arange(ny) + 0.5) / ny * cell[1] - cell[1] / 2
        core = eps_c > 0.5 * (wg.n_box**2 + wg.n_core**2)
        clad = (y[None, :] > -wg.height / 2) & ~core
        core_frac = float(dens_c[core].sum() / total)
        clad_frac = float(dens_c[clad].sum() / total)

        ex, ey, _ = fractions
        mode = Mode(
            band=band,
            neff=float(neff),
            ng=float(1.0 / vg),
            pol="TE" if ex >= ey else "TM",
            fractions=fractions,
            core_fraction=core_frac,
            clad_fraction=clad_frac,
        )
        if keep_fields:
            ec = _centered(e, eps, cell, wg)
            mode.fields = {
                "x": x, "y": y, "eps": eps_c,
                "Ex": ec[..., 0], "Ey": ec[..., 1], "Ez": ec[..., 2],
            }
        modes.append(mode)
    return modes
