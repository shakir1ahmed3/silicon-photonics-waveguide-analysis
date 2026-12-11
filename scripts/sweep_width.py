"""Strip width sweep: guided-mode map (air) and sensing response (water).

S_wg = d n_eff / d n_clad is taken from water (1.330) vs analyte (1.335).
Output: data/width_sweep_modes.csv, data/width_sweep_sensing.csv
"""

import numpy as np
from _common import DATA, N_ANALYTE, N_WATER, RESOLUTION, Timer, done, load_rows, pick, write_rows

from siphotonics.mpb_solver import StripWaveguide, solve_modes

MODES, SENSE = DATA / "width_sweep_modes.csv", DATA / "width_sweep_sensing.csv"
mode_rows, sense_rows = load_rows(MODES), load_rows(SENSE)
for width in np.round(np.arange(0.30, 0.801, 0.05), 3):
    if done(sense_rows, width=float(width)):
        continue
    wg = StripWaveguide(width=float(width))
    with Timer() as t:
        air = solve_modes(wg, num_bands=4, resolution=RESOLUTION)
        water = solve_modes(wg.with_(n_clad=N_WATER), num_bands=2, resolution=RESOLUTION)
        analyte = solve_modes(wg.with_(n_clad=N_ANALYTE), num_bands=2, resolution=RESOLUTION)
    counts = {"TE": 0, "TM": 0}
    for m in air:
        mode_rows.append({
            "width": float(width), "mode": f"{m.pol}{counts[m.pol]}", "band": m.band,
            "neff": m.neff, "ng": m.ng, "Ex_frac": m.fractions[0], "Ey_frac": m.fractions[1],
            "core_fraction": m.core_fraction,
        })
        counts[m.pol] += 1
    for pol in ("TE", "TM"):
        mw, ma = pick(water, pol), pick(analyte, pol)
        if mw is None or ma is None:
            continue
        sense_rows.append({
            "width": float(width), "pol": pol,
            "neff_water": mw.neff, "neff_analyte": ma.neff,
            "S_wg": (ma.neff - mw.neff) / (N_ANALYTE - N_WATER),
            "clad_fraction_water": mw.clad_fraction, "ng_water": mw.ng,
        })
    print(f"width {width}: {[(m.pol, round(m.neff, 4)) for m in air]} ({t.s:.0f}s)", flush=True)
    write_rows(MODES, mode_rows)
    write_rows(SENSE, sense_rows)
