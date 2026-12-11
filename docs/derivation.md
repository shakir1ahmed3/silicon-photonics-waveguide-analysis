# TM modes of an asymmetric slab waveguide

This note derives the dispersion relation solved by [`siphotonics.slab`](../src/siphotonics/slab.py)
and explains why the textbook form needs care when solved numerically.

## Geometry and conventions

| Region | Range | Index |
|---|---|---|
| Top cladding (air) | $x > 0$ | $n_t = 1.00$ |
| Core (Si) | $-h < x < 0$ | $n_c = 3.47$ |
| Substrate (SiO₂) | $x < -h$ | $n_s = 1.44$ |

$h = 220$ nm and $\lambda_0 = 1550$ nm. The structure is uniform in $y$ and fields vary as
$e^{j(\omega t - \beta z)}$, so $\partial_y = 0$ and $\partial_z = -j\beta$.
Write $\varepsilon_i = n_i^2$ (relative permittivity) and $k_0 = 2\pi/\lambda_0$.

## 1. Field equation for $H_y$

Maxwell's curl equations in a source-free, piecewise-homogeneous medium are

$$
\nabla\times\mathbf{E} = -j\omega\mu_0\mathbf{H}, \qquad
\nabla\times\mathbf{H} = j\omega\varepsilon_0\varepsilon\,\mathbf{E}.
$$

With $\partial_y = 0$ the equations split into two independent sets. The TM set contains
$(H_y, E_x, E_z)$:

$$
E_x = \frac{\beta}{\omega\varepsilon_0\varepsilon}H_y, \qquad
E_z = \frac{1}{j\omega\varepsilon_0\varepsilon}\frac{dH_y}{dx}, \qquad
\frac{dE_z}{dx} + j\beta E_x = j\omega\mu_0 H_y .
$$

Substituting the first two into the third, inside any one layer ($\varepsilon$ constant), gives

$$
\frac{d^2H_y}{dx^2} + \left(k_0^2 n_i^2 - \beta^2\right)H_y = 0 .
$$

## 2. Solutions in each layer

A guided mode needs $k_0\max(n_t, n_s) < \beta < k_0 n_c$. Define

$$
k_x = \sqrt{k_0^2 n_c^2 - \beta^2}, \qquad
\gamma_t = \sqrt{\beta^2 - k_0^2 n_t^2}, \qquad
\gamma_s = \sqrt{\beta^2 - k_0^2 n_s^2},
$$

all real and positive. The field oscillates in the core and decays in both claddings:

$$
H_y(x) =
\begin{cases}
A\,e^{-\gamma_t x} & x > 0 \\
B\cos(k_x x) + C\sin(k_x x) & -h < x < 0 \\
D\,e^{\gamma_s (x + h)} & x < -h
\end{cases}
$$

## 3. Boundary conditions

The tangential fields $H_y$ and $E_z$ are continuous. From the expression for $E_z$ above,
this means $H_y$ and $\dfrac{1}{\varepsilon}\dfrac{dH_y}{dx}$ are continuous.

At $x = 0$:

$$
B = A, \qquad \frac{k_x}{\varepsilon_c}C = -\frac{\gamma_t}{\varepsilon_t}A .
$$

At $x = -h$:

$$
B\cos(k_x h) - C\sin(k_x h) = D, \qquad
\frac{k_x}{\varepsilon_c}\left[B\sin(k_x h) + C\cos(k_x h)\right] = \frac{\gamma_s}{\varepsilon_s}D .
$$

## 4. Characteristic equation

Introduce the TM-weighted decay constants

$$
\bar\gamma_t = \frac{\varepsilon_c}{\varepsilon_t}\gamma_t, \qquad
\bar\gamma_s = \frac{\varepsilon_c}{\varepsilon_s}\gamma_s .
$$

The $x=0$ conditions give $C = -(\bar\gamma_t/k_x)\,B$. Substituting into the two $x=-h$
conditions and dividing one by the other eliminates $B$ and $D$:

$$
\boxed{\;
\tan(k_x h) = \frac{k_x\left(\bar\gamma_t + \bar\gamma_s\right)}{k_x^2 - \bar\gamma_t\bar\gamma_s}
= \frac{\dfrac{\varepsilon_c\gamma_t}{\varepsilon_t k_x} + \dfrac{\varepsilon_c\gamma_s}{\varepsilon_s k_x}}
       {1 - \dfrac{\varepsilon_c^2\,\gamma_t\gamma_s}{\varepsilon_t\varepsilon_s k_x^2}}
\;}
$$

Setting $\varepsilon_c/\varepsilon_t = \varepsilon_c/\varepsilon_s = 1$ recovers the TE equation.

## 5. A pole-free form for numerical work

Using $\tan(a+b) = (\tan a + \tan b)/(1 - \tan a\tan b)$, the right-hand side is
$\tan\!\left[\arctan(\bar\gamma_t/k_x) + \arctan(\bar\gamma_s/k_x)\right]$. Equating the
arguments, modulo $\pi$:

$$
\boxed{\;k_x h = m\pi + \arctan\frac{\bar\gamma_t}{k_x} + \arctan\frac{\bar\gamma_s}{k_x},
\qquad m = 0, 1, 2, \dots\;}
$$

This is the form the code solves, for three reasons:

- **No poles.** $\tan(k_x h)$ diverges at $k_x h = \pi/2 + p\pi$, and the right-hand side
  diverges where $k_x^2 = \bar\gamma_t\bar\gamma_s$. Across either pole, $\mathrm{LHS}-\mathrm{RHS}$
  changes sign without passing through zero. A root finder that counts sign changes therefore
  reports false modes. The original coursework notebook did this and reported three TM modes
  (n_eff = 1.446, 1.883, 2.990); only 1.883 is a real mode.
- **Labelled modes.** The integer $m$ is the mode order.
- **Bracketed roots.** For each $m$ the residual decreases monotonically in $\beta$, so a
  mode exists only if the residual changes sign between $\beta = k_0 n_s$ and $\beta = k_0 n_c$.
  When it does, Brent's method converges to it.

## 6. Cut-off

Mode $m$ is cut off when $\beta \to k_0 n_s$ (so $\gamma_s \to 0$):

$$
h_c^{(m)} = \frac{m\pi + \arctan\!\left(\dfrac{\varepsilon_c}{\varepsilon_t}
\sqrt{\dfrac{n_s^2 - n_t^2}{n_c^2 - n_s^2}}\right)}{k_0\sqrt{n_c^2 - n_s^2}} .
$$

For the Si/SiO₂/air slab at 1550 nm the TM₁ cut-off is $h_c^{(1)} = 349$ nm (TE₁: 270 nm),
so the 220 nm slab supports **exactly one TM mode** and one TE mode:

| Mode | $n_\mathrm{eff}$ | $\beta$ (rad/µm) |
|---|---|---|
| TE₀ | 2.824653 | 11.4502 |
| TM₀ | 1.883435 | 7.6348 |

Because the slab is asymmetric, even the fundamental mode ($m=0$) has a cut-off: 25 nm for TE₀
but 103 nm for TM₀. The factor $\varepsilon_c/\varepsilon_t \approx 12$ makes the TM arctangent
term much larger, so TM modes need a thicker core. The same factor explains why TM₀ is much less
tightly confined than TE₀ at $h = 220$ nm.
