# Problem #1: TM Slab Mode Characteristic Equation Derivation

Consider a planar slab of **Si** (core index \(n_{\text{Si}} = 3.47\)) of thickness  
\(h = 220 \, \text{nm}\) at \(\lambda_0 = 1550 \, \text{nm}\).

- **Top cladding:** air (\(n_t = 1.00\))  
- **Substrate:** SiO₂ (\(n_s = 1.44\))

---

### (a)
Derive the **TM mode characteristic equation** for this asymmetric slab starting from **Maxwell’s equations**, using \(H_y\) as the main field component.  

Express the final transcendental equation in terms of:



\[
k_0 = \frac{2\pi}{\lambda_0}, \quad \beta, \quad k_x, \quad \gamma_t, \quad \gamma_s
\]



where:
- \(k_x\) = transverse wavenumber in the Si core  
- \(\gamma_t, \gamma_s\) = decay constants in air and SiO₂


### (b)
Using the characteristic equation, determine:
- The **number of guided TM modes**  
- Their **propagation constants** \(\beta_m\)  

You may solve graphically or numerically using **MATLAB, Python, or any programming platform of your choice**.

---
# Problem #1: TM Slab Mode Characteristic Equation Derivation

Consider a planar asymmetric slab waveguide consisting of **silicon (Si)** with refractive index  
\( n_{\mathrm{Si}} = 3.47 \) and thickness \( h = 220~\mathrm{nm} \), operating at free-space wavelength  
\( \lambda_0 = 1550~\mathrm{nm} \).

- **Top cladding:** air, \( n_t = 1.00 \)
- **Substrate:** SiO₂, \( n_s = 1.44 \)

## (a) Derive the TM Mode Characteristic Equation

Derive the **TM mode characteristic equation** for this asymmetric slab waveguide, starting from Maxwell’s equations and using \( H_y \) as the principal field component.  
Express the final transcendental equation in terms of:  
\( k_0 = \frac{2\pi}{\lambda_0} \), \( \beta \), \( k_x \), \( \gamma_t \), \( \gamma_s \),  
where  
- \( k_x \): transverse wavenumber in the Si core  
- \( \gamma_t, \gamma_s \): decay constants in air and SiO₂, respectively.

### Geometry
- **Core (Si):** \(-h < x < 0\), refractive index \( n_{\mathrm{Si}} \)
- **Top cladding (air):** \( x > 0 \), refractive index \( n_t \)
- **Substrate (SiO₂):** \( x < -h \), refractive index \( n_s \)

For TM modes, the dominant magnetic field component is  
\[
H_y(x,z,t) = H_y(x)\, e^{j(\beta z - \omega t)}
\]

### Step 1: Wave Equation for \( H_y \)
Starting from Maxwell’s equations in a source-free, linear, isotropic medium:  
\[
\nabla \times \mathbf{E} = -j\omega\mu_0 \mathbf{H}, \qquad
\nabla \times \mathbf{H} = j\omega\varepsilon \mathbf{E}
\]

Eliminating \( \mathbf{E} \), the magnetic field satisfies the Helmholtz equation:  
\[
\nabla^2 H_y + k_0^2 n^2 H_y = \beta^2 H_y
\]

Since the field varies only transversely (in the \(x\)-direction):  
\[
\frac{d^2 H_y}{dx^2} + (k_0^2 n^2 - \beta^2) H_y = 0
\]

### Step 2: Transverse Propagation Constants
Define the transverse wavenumbers in each region:

- **Core (Si):**  
  \[
  k_x^2 = k_0^2 n_{\mathrm{Si}}^2 - \beta^2 \quad \text{(oscillatory)}
  \]

- **Top cladding (air):**  
  \[
  \gamma_t^2 = \beta^2 - k_0^2 n_t^2 \quad \text{(evanescent)}
  \]

- **Substrate (SiO₂):**  
  \[
  \gamma_s^2 = \beta^2 - k_0^2 n_s^2 \quad \text{(evanescent)}
  \]

### Step 3: Field Solutions \( H_y(x) \)
- **Top cladding** (\( x > 0 \)):  
  \[
  H_y^{(t)}(x) = A\, e^{-\gamma_t x}
  \]

- **Core** (\( -h < x < 0 \)):  
  \[
  H_y^{(c)}(x) = B \cos(k_x x) + C \sin(k_x x)
  \]

- **Substrate** (\( x < -h \)):  
  \[
  H_y^{(s)}(x) = D\, e^{\gamma_s (x + h)}
  \]

### Step 4: Boundary Conditions for TM Modes
The tangential field components must be continuous across the interfaces:

1. \( H_y \) is continuous  
2. \( \frac{1}{\varepsilon} \frac{dH_y}{dx} \) is continuous  
   (since \( E_z = \frac{1}{j\omega\varepsilon} \frac{dH_y}{dx} \))

### Step 5: Boundary Conditions at \( x = 0 \)
- Continuity of \( H_y \):  
  \[
  B = A
  \]

- Continuity of \( \frac{1}{\varepsilon} \frac{dH_y}{dx} \):  
  \[
  \frac{k_x}{\varepsilon_{\mathrm{Si}}} C = -\frac{\gamma_t}{\varepsilon_t} A
  \]

### Step 6: Boundary Conditions at \( x = -h \)
- Continuity of \( H_y \):  
  \[
  B \cos(k_x h) - C \sin(k_x h) = D
  \]

- Continuity of \( \frac{1}{\varepsilon} \frac{dH_y}{dx} \):  
  \[
  \frac{k_x}{\varepsilon_{\mathrm{Si}}} \left[ B \sin(k_x h) + C \cos(k_x h) \right] = \frac{\gamma_s}{\varepsilon_s} D
  \]

### Step 7: TM Mode Characteristic Equation
After eliminating the amplitude constants \( A, B, C, D \), the characteristic equation for TM modes in the asymmetric slab waveguide is obtained as:

$$
\tan(k_x h) =
\frac{
  \dfrac{\varepsilon_{\mathrm{Si}} \gamma_s}{\varepsilon_s k_x} +
  \dfrac{\varepsilon_{\mathrm{Si}} \gamma_t}{\varepsilon_t k_x}
}{
  1 - \dfrac{\varepsilon_{\mathrm{Si}}^2 \gamma_s \gamma_t}{\varepsilon_s \varepsilon_t k_x^2}
}
$$

### Definitions
\[
k_0 = \frac{2\pi}{\lambda_0}, \qquad
k_x = \sqrt{k_0^2 n_{\mathrm{Si}}^2 - \beta^2}
\]
\[
\gamma_t = \sqrt{\beta^2 - k_0^2 n_t^2}, \qquad
\gamma_s = \sqrt{\beta^2 - k_0^2 n_s^2}
\]

**This completes the derivation of the TM mode characteristic equation for the asymmetric silicon slab waveguide.**