"""Save cropped mode fields for plotting (strip TE0/TM0 at 90 and 70 deg, coupler supermodes).

Output: data/mode_profiles.npz
"""

import numpy as np
from _common import DATA, RESOLUTION

from siphotonics.mpb_solver import StripWaveguide, solve_modes

cases = {
    "strip90": (StripWaveguide(), 2),
    "strip70": (StripWaveguide(sidewall_angle=70.0), 2),
    "coupler90": (StripWaveguide(gap=0.20), 2),
}
out = {}
for name, (wg, nb) in cases.items():
    modes = solve_modes(wg, num_bands=nb, resolution=RESOLUTION, keep_fields=True)
    half_x = 0.8 if wg.gap is None else 1.4
    for m in modes:
        f = m.fields
        ix = np.abs(f["x"]) <= half_x
        iy = np.abs(f["y"]) <= 0.5
        sub = np.ix_(ix, iy)
        key = f"{name}_b{m.band}"
        out[f"{key}_x"] = f["x"][ix].astype(np.float32)
        out[f"{key}_y"] = f["y"][iy].astype(np.float32)
        out[f"{key}_eps"] = f["eps"][sub].astype(np.float16)
        # |E|^2 per component, peak-normalised (keeps the file small)
        comps = np.stack([np.abs(f[c][sub]) ** 2 for c in ("Ex", "Ey", "Ez")])
        out[f"{key}_E2"] = (comps / comps.sum(axis=0).max()).astype(np.float16)
        out[f"{key}_meta"] = np.array([m.neff, m.ng, *m.fractions, m.core_fraction])
        out[f"{key}_pol"] = np.array(m.pol)
        print(name, m.band, m.pol, round(m.neff, 5), flush=True)

np.savez_compressed(DATA / "mode_profiles.npz", **out)
print("wrote data/mode_profiles.npz", flush=True)
