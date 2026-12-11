# Silicon photonics waveguide analysis

[![tests](https://github.com/shakir1ahmed3/silicon-photonics-waveguide-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/shakir1ahmed3/silicon-photonics-waveguide-analysis/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)

Mode analysis of silicon-on-insulator (SOI) waveguides at 1550 nm: an analytical slab solver,
full-vector eigenmode simulations with [MIT MPB](https://mpb.readthedocs.io/), and three design
studies built on them. These cover sidewall-angle tolerance, directional couplers, and a
Mach–Zehnder refractive-index sensor.

![Fundamental TE and TM modes of a 600 × 220 nm Si strip, vertical and 70° sidewalls](figures/strip_mode_profiles.png)

## Highlights

| Study | Finding |
|---|---|
| **Slab modes** ([01](notebooks/01_slab_modes.ipynb)) | A 220 nm Si slab carries exactly one TM mode (n_eff = 1.883435). The textbook `tan` form of the mode condition has poles, and a sign-change root search reports two false modes; the pole-free phase form avoids this. The analytical solver agrees with MPB to 2×10⁻⁶ and converges at second order. |
| **Strip waveguide** ([02](notebooks/02_strip_waveguide.ipynb)) | MPB does no sub-pixel smoothing on `Prism(height=inf)`, so n_eff jumps around with resolution. A finite prism height fixes it. At 128 px/µm, n_eff is within 6.4×10⁻⁴ of the 192 px/µm value, and the cladding-induced index *changes* used for sensing agree to 2×10⁻⁶. Width sweep: TE₀ + TM₀ only from 350 to 600 nm. Near 650 nm, TM₀ and TE₁ **hybridize** because the oxide substrate breaks the vertical symmetry. |
| **Sidewall tolerance** ([03](notebooks/03_sidewall_and_coupler.ipynb)) | A 70° etch lowers TE₀ n_eff by 0.10 but TM₀ by only 0.03. Coupling length is **non-monotonic** in angle: 165 µm at 90°, a peak of 177 µm at 77.5°, 173 µm at 70°. Spot checks at 192 px/µm agree within 1%. L_c grows as e^(g/g₀) with gap, with g₀ ≈ 102 nm for vertical walls and 107 nm at 70°. |
| **MZI sensor** ([04](notebooks/04_mzi_sensor.ipynb)) | Treating the arm index difference as constant overestimates the free spectral range 2.7× (64.5 vs 24.3 nm) and gets the fringe shift wrong in sign (+5400 vs **−2040 nm/RIU**). Two independent group-index routes (fit vs MPB group velocity) agree to 4 digits. At 600 nm width TM₀ is 4.7× more sensitive than TE₀. TE only wins below ≈ 330 nm, close to cut-off. |

## Repository layout

```text
src/siphotonics/      Python package
  slab.py             analytical TE/TM asymmetric-slab solver (numpy/scipy)
  mpb_solver.py       strip / coupler eigenmodes with MPB (sidewall angle, gap, cladding)
  coupler.py          coupling length, power transfer, gap-dependence fit
  mzi.py              MZI transfer function, sensitivities, quadrature points, FSR, LOD
  dispersion.py       n_eff(λ) fits and group index
  plotstyle.py        shared figure style (colour-blind-safe palette)
notebooks/            01–04: analysis and figures (read data/, no Meep needed)
scripts/              MPB sweeps that generate data/ (run in the Meep environment)
data/                 simulation results (CSV, NPZ)
figures/              figures produced by the notebooks
docs/derivation.md    TM characteristic equation from Maxwell's equations
tests/                pytest suite for the analytical modules
```

## Quick start

The analytical modules, tests and notebooks run anywhere:

```bash
pip install -e ".[dev]"
pytest
python scripts/execute_notebooks.py        # re-runs notebooks/ and rewrites figures/
```

Re-running the MPB simulations needs Meep, which runs on Linux, macOS or WSL:

```bash
conda env create -f environment.yml && conda activate meep_env
bash scripts/run_all.sh                    # every simulation, 4 processes in parallel, logs in logs/
```

Or run one study at a time, for example `PYTHONPATH=src python scripts/sweep_width.py`. Each sweep
writes one CSV in `data/`, saves after every point, and skips points already saved, so an
interrupted run can simply be restarted. `SIPH_RES` overrides the resolution: 128 px/µm by
default, 192 for the coupler gap sweep. A full run takes a few hours on a 4-core laptop.

```python
from siphotonics.slab import SlabWaveguide, solve_modes
from siphotonics.mpb_solver import StripWaveguide, solve_modes as mpb_modes

solve_modes(SlabWaveguide(0.22, n_core=3.47, n_top=1.0, n_sub=1.44), "TM")
# [SlabMode(pol='TM', order=0, neff=1.88343..., beta=7.6348...)]

mpb_modes(StripWaveguide(width=0.6, sidewall_angle=70, gap=0.2), num_bands=2)
# even and odd TE supermodes of a directional coupler
```

## Methods and assumptions

- **Geometry**: Si strip 220 nm thick on a 2 µm BOX, base width 600 nm unless swept; with sloped
  sidewalls the base width is held fixed. Couplers use identical strips, and the gap is
  measured at the base.
- **Materials**: n_Si = 3.476, n_SiO₂ = 1.444, water 1.330, analyte 1.335. These are
  constant, so the dispersion study is waveguide dispersion only. The slab problem uses 3.47 / 1.44.
- **Solver**: MPB with no symmetry constraint. Bands are searched together, then classified as
  TE-like or TM-like by whichever of |E_x|² and |E_y|² dominates. The group index comes from
  MPB's group velocity. Sweeps run at 128 px/µm (192 for the coupler gap sweep, where the
  supermode splitting is small) in a 4 µm tall supercell.
- **Sensor**: lossless MZI with ideal 50:50 splitters, 1 mm air-clad reference arm. The
  detection limit assumes a 1 mrad phase resolution.

## Background

This started as coursework for a silicon-photonics module (EEE 6002). It was then
rebuilt as a reusable package, with independent validation, mesh-convergence checks and
extended parameter studies. The rebuild found and fixed three problems in the original
analysis: false modes from the pole trap, MPB running without sub-pixel smoothing, and the
constant-Δn assumption in the sensor model.

## License

MIT, see [LICENSE](LICENSE).
