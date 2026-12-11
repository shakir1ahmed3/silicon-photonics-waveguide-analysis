"""Cross-check the analytical slab solver against MPB (1D cross-section).

Output: data/slab_mpb_validation.csv
"""

import warnings

warnings.filterwarnings("ignore", message=r"Signature .* does not match")

import meep as mp  # noqa: E402
import numpy as np  # noqa: E402
from _common import DATA, write_rows  # noqa: E402
from meep import mpb  # noqa: E402

from siphotonics.slab import SlabWaveguide, solve_modes  # noqa: E402

if (DATA / "slab_mpb_validation.csv").exists():
    raise SystemExit("data/slab_mpb_validation.csv exists; delete it to recompute")

mp.verbosity(0)
mpb.verbosity(0)

H, N_SI, N_AIR, N_OX, LAM = 0.22, 3.47, 1.0, 1.44, 1.55
analytic = {m.name: m.neff for pol in ("TE", "TM")
            for m in solve_modes(SlabWaveguide(H, N_SI, N_AIR, N_OX, LAM), pol)}
omega = 1 / LAM
rows = []
for res in (64, 128, 256, 512, 1024):
    geometry = [
        mp.Block(size=mp.Vector3(mp.inf, 4.0, mp.inf), center=mp.Vector3(0, -H / 2 - 2.0),
                 material=mp.Medium(index=N_OX)),
        mp.Block(size=mp.Vector3(mp.inf, H, mp.inf), material=mp.Medium(index=N_SI)),
    ]
    out = {"resolution": res}
    for band in (1, 2):
        ms = mpb.ModeSolver(geometry_lattice=mp.Lattice(size=mp.Vector3(0, 8, 0)),
                            geometry=geometry, default_material=mp.Medium(index=N_AIR),
                            resolution=res, num_bands=band)
        k = ms.find_k(mp.NO_PARITY, omega, band, band, mp.Vector3(0, 0, 1), 1e-9,
                      2.0 * omega, N_OX * omega, N_SI * omega)[0]
        ms.solve_kpoint(mp.Vector3(0, 0, k))
        e = np.squeeze(ms.get_efield(band, bloch_phase=False))
        ex, ey = ((np.abs(e[..., i]) ** 2).sum() for i in (0, 1))
        name = "TE0" if ex > ey else "TM0"  # slab TE: E parallel to the slab (x)
        out[f"neff_{name}_mpb"] = k / omega
    for name in ("TE0", "TM0"):
        out[f"neff_{name}_analytic"] = analytic[name]
        out[f"err_{name}"] = out[f"neff_{name}_mpb"] - analytic[name]
    print(out, flush=True)
    rows.append(out)
write_rows(DATA / "slab_mpb_validation.csv", rows)
