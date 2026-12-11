"""Mode analysis tools for silicon-on-insulator (SOI) photonic waveguides.

Modules
-------
slab        Analytical TE/TM modes of an asymmetric slab (numpy/scipy only).
mzi         Mach-Zehnder interferometer sensor model.
coupler     Directional-coupler relations (coupling length, gap scaling).
dispersion  Group index from sampled n_eff(lambda).
mpb_solver  Strip waveguide / coupler eigenmodes with MIT MPB (needs Meep).

All lengths are in micrometres.
"""

from . import coupler, dispersion, mzi, slab

__all__ = ["coupler", "dispersion", "mzi", "slab"]
__version__ = "0.1.0"
