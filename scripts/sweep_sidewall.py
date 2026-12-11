"""Sidewall-angle tolerance: single-strip modes and coupler length vs angle.

Output: data/sidewall_sweep.csv (128 px/um). With SIPH_RES set, writes
data/sidewall_sweep_res<R>.csv; SIPH_ANGLES="70,77.5,90" picks a subset
(used to check the 128 px/um curve at 192 px/um).
"""

import os

import numpy as np
from _common import WAVELENGTH, Timer, done, load_rows, out_path, pick, resolution, write_rows

from siphotonics.coupler import coupling_length
from siphotonics.mpb_solver import StripWaveguide, solve_modes

GAP = 0.20
RESOLUTION = resolution(128)
OUT = out_path("sidewall_sweep", RESOLUTION, 128)
ANGLES = ([float(a) for a in os.environ["SIPH_ANGLES"].split(",")]
          if "SIPH_ANGLES" in os.environ else np.arange(70.0, 90.01, 2.5))
rows = load_rows(OUT)
for angle in ANGLES:
    if done(rows, sidewall_angle=float(angle)):
        continue
    wg = StripWaveguide(sidewall_angle=float(angle))
    with Timer() as t:
        single = solve_modes(wg, num_bands=2, resolution=RESOLUTION)
        pair = solve_modes(wg.with_(gap=GAP), num_bands=2, resolution=RESOLUTION)
    te, tm = pick(single, "TE"), pick(single, "TM")
    even, odd = pair[0], pair[1]
    assert even.pol == odd.pol == "TE", (even, odd)
    row = {
        "sidewall_angle": float(angle),
        "top_width": wg.top_width,
        "neff_TE0": te.neff, "ng_TE0": te.ng, "core_TE0": te.core_fraction,
        "neff_TM0": tm.neff, "ng_TM0": tm.ng, "core_TM0": tm.core_fraction,
        "gap": GAP,
        "neff_even": even.neff, "neff_odd": odd.neff,
        "Lc_um": float(coupling_length(even.neff, odd.neff, WAVELENGTH)),
        "seconds": round(t.s, 1),
    }
    print(row, flush=True)
    rows.append(row)
    write_rows(OUT, rows)
