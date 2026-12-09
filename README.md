# Silicon Photonics Waveguide Analysis & Biosensor Simulation

Analytical and numerical electromagnetic mode analysis of silicon-on-insulator (SOI) waveguides using Python and MIT Photonic Bands (MPB / Meep). Topics covered include asymmetric slab waveguide TM mode derivation, 2D strip waveguide mode profiling, C-band effective index dispersion, and refractive-index biosensing with water cladding.

## Repository Structure

```text
silicon-photonics-waveguide-analysis/
├── data/
│   └── neff_vs_wavelength_Cband.csv     # C-band effective index dispersion data
├── docs/
│   ├── assignment1.md                   # Analytical TM slab mode derivation
│   ├── Assignment1.docx                 # Full write-up (Word)
│   ├── Assignment1.pdf                  # Compiled report
│   ├── Assignment1_1.pdf                # Report variant
│   └── 1024062375-Assignment1.pdf       # Submitted report PDF
├── notebooks/
│   ├── assignment1q1.ipynb              # Graphical/numerical TM slab mode solver
│   ├── assignment1q2.ipynb              # MPB slab & strip waveguide mode profiles
│   ├── assignment1q2-up.ipynb           # Updated MPB waveguide mode analysis
│   ├── q2.ipynb                         # Extended waveguide mode simulations
│   ├── q4.ipynb                         # Waveguide dispersion / parameter study
│   └── q5.ipynb                         # Water- vs. air-cladding refractive index sensing
├── meep_env.yml                         # Conda environment specification (Meep/MPB)
├── .gitignore
└── README.md
```

## Key Topics

1. **Asymmetric Slab Waveguide (TM Modes)**
   - Derivation of the TM characteristic equation from Maxwell's equations for a 220 nm Si core ($n_{\text{Si}} = 3.47$) on $\text{SiO}_2$ ($n_s = 1.44$) with air top cladding ($n_t = 1.00$) at $\lambda_0 = 1550\text{ nm}$.
   - Numerical root finding for guided TM modes and propagation constants $\beta_m$ (`notebooks/assignment1q1.ipynb`).
2. **2D Mode Solving & Field Profiling (MPB)**
   - Effective index ($n_{\text{eff}}$), mode field visualization ($H_y$, $E_z$), and dielectric cross-sections (`notebooks/assignment1q2.ipynb`, `notebooks/assignment1q2-up.ipynb`, `notebooks/q2.ipynb`).
3. **C-Band Dispersion & Parameter Sweeps**
   - Wavelength-dependent effective index analysis across the telecom C-band (`data/neff_vs_wavelength_Cband.csv`, `notebooks/q4.ipynb`).
4. **Refractive Index Biosensing**
   - Comparison of $n_{\text{eff}}$ and phase shift $\Delta\phi$ between air cladding and pure water cladding for interferometric sensing (`notebooks/q5.ipynb`).

## Environment Setup

```bash
conda env create -f meep_env.yml
conda activate meep_env
jupyter lab
```
