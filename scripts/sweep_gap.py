"""Directional-coupler length vs gap, for vertical and 70 deg sidewalls.

Runs at 192 px/um by default: at large gaps the even/odd splitting is only
~1e-3, and at 128 px/um the sloped-sidewall discretisation error is a
noticeable fraction of it (L_c at a 400 nm gap changed by >3x with cell width).

Each sidewall angle writes its own file, so the two can run as separate
processes: SIPH_ANGLES=90 / SIPH_ANGLES=70.
Output: data/coupler_gap_sweep_<angle>deg.csv
"""

import os

import numpy as np
from _common import DATA, WAVELENGTH, Timer, done, load_rows, resolution, write_rows

from siphotonics.coupler import coupling_length
from siphotonics.mpb_solver import StripWaveguide, solve_modes

RES = resolution(192)
ANGLES = [float(a) for a in os.environ.get("SIPH_ANGLES", "90,70").split(",")]
suffix = "" if RES == 192 else f"_res{RES}"

for angle in ANGLES:
    out = DATA / f"coupler_gap_sweep_{angle:g}deg{suffix}.csv"
    rows = load_rows(out)
    for gap in np.round(np.arange(0.10, 0.401, 0.05), 3):
        if done(rows, gap=float(gap)):
            continue
        wg = StripWaveguide(sidewall_angle=angle, gap=float(gap))
        with Timer() as t:
            even, odd = solve_modes(wg, num_bands=2, resolution=RES)
        assert even.pol == odd.pol == "TE", (even, odd)
        row = {
            "sidewall_angle": angle,
            "gap": float(gap),
            "top_gap": float(gap) + 2 * wg.inset,
            "neff_even": even.neff,
            "neff_odd": odd.neff,
            "Lc_um": float(coupling_length(even.neff, odd.neff, WAVELENGTH)),
            "resolution": RES,
            "seconds": round(t.s, 1),
        }
        print(row, flush=True)
        rows.append(row)
        write_rows(out, rows)
