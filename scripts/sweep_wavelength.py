"""n_eff(lambda) and MPB group index of the MZI sensor waveguide (70 deg strip).

Material dispersion is neglected (constant n_Si, n_SiO2, n_water), so this is
waveguide dispersion only.
Output: data/sensor_dispersion.csv
"""

import numpy as np
from _common import DATA, N_ANALYTE, N_WATER, RESOLUTION, Timer, done, load_rows, pick, write_rows

from siphotonics.mpb_solver import StripWaveguide, solve_modes

SENSOR = StripWaveguide(sidewall_angle=70.0)
OUT = DATA / "sensor_dispersion.csv"
rows = load_rows(OUT)
for lam in np.round(np.linspace(1.50, 1.60, 11), 4):
    if done(rows, wavelength_um=float(lam)):
        continue
    row = {"wavelength_um": float(lam)}
    with Timer() as t:
        for tag, n_clad in (("air", 1.0), ("water", N_WATER), ("analyte", N_ANALYTE)):
            m = pick(solve_modes(SENSOR.with_(n_clad=n_clad), wavelength=float(lam),
                                 num_bands=1, resolution=RESOLUTION), "TE")
            row[f"neff_{tag}"] = m.neff
            row[f"ng_{tag}"] = m.ng
    row["seconds"] = round(t.s, 1)
    print(row, flush=True)
    rows.append(row)
    write_rows(OUT, rows)
