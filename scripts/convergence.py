"""Resolution convergence of n_eff and of the sensing index shift.

Output: data/convergence.csv
"""

from _common import DATA, N_ANALYTE, N_WATER, Timer, done, load_rows, pick, write_rows

from siphotonics.mpb_solver import StripWaveguide, solve_modes

OUT = DATA / "convergence.csv"
rows = load_rows(OUT)
# 192 px/um already changes n_eff by < 5e-4 relative to 128, so the sweeps use 128.
for res in (32, 48, 64, 96, 128, 192):
    for angle in (90.0, 70.0):
        if done(rows, resolution=res, sidewall_angle=angle):
            continue
        wg = StripWaveguide(sidewall_angle=angle)
        out = {"resolution": res, "sidewall_angle": angle}
        with Timer() as t:
            for tag, n_clad in (("air", 1.0), ("water", N_WATER), ("analyte", N_ANALYTE)):
                modes = solve_modes(wg.with_(n_clad=n_clad), num_bands=2, resolution=res)
                for pol in ("TE", "TM"):
                    m = pick(modes, pol)
                    out[f"neff_{pol}0_{tag}"] = m.neff if m else float("nan")
        out["seconds"] = round(t.s, 1)
        print(out, flush=True)
        rows.append(out)
        write_rows(OUT, rows)
