[README.md](https://github.com/user-attachments/files/36650933/README.md)
# Supersonic Panel Flutter

Master's in Aerodynamics · Sorbonne Université · December 2026

1. [Project report (PDF)](./Supersonic_Panel_Flutter.pdf) — physical model, mathematical derivation, convergence studies and discussion of the results.
2. [MATLAB code](./superpaf_fem.m) — finite element assembly, modal analysis, time integration and generation of figures and data.

## Why study panel flutter?

In supersonic flow, a small disturbance can set a thin panel vibrating. Depending on the flow conditions, the motion may die out or grow from one cycle to the next. This oscillatory instability, known as **flutter**, results from the interaction of aerodynamic, elastic and inertial forces. Sustained growth can damage the structure.

We wanted to predict when these oscillations start to grow and understand how the way a panel is supported affects that threshold.

## Why did the stiffer panel appear to flutter first?

Our first simulations predicted flutter at Mach 2.40 for the simply supported panel and Mach 2.21 for the clamped panel. That surprised us because clamping both ends restricts rotation and raises the panel's natural frequencies.

The two simulations used different freestream pressures. The simply supported panel was tested at 13,000 Pa and the clamped panel at 25,714 Pa. With both the pressure and the supports changing, we could not tell how much of the difference came from the supports alone.

We therefore ran both configurations at each pressure, using the same geometry, material properties and freestream density.

| Freestream pressure | End supports | Critical Mach, modal analysis | Critical Mach, Newmark |
|---:|---|---:|---:|
| 13,000 Pa | Simply supported | 2.4017 | 2.4023 |
| 13,000 Pa | Clamped | 4.7799 | 4.7798 |
| 25,714 Pa | Simply supported | — | — |
| 25,714 Pa | Clamped | 2.2058 | 2.2059 |

**At 13,000 Pa, clamping both ends nearly doubled the predicted critical Mach number, from 2.40 to 4.78.** For the clamped panel, raising the pressure to 25,714 Pa brought the threshold down to Mach 2.21.

The dashes mark a case where oscillations were already growing at Mach 1.6, the first point in the sweep. They continued to grow at every Mach number tested up to 5. We could therefore identify no transition from stable to unstable motion within that range.

## Physical model

We modelled a thin aluminium panel 0.5 m long and 1.35 mm thick. Assuming that its width is much greater than its length lets us describe bending using a single displacement field, $v(x,t)$, along the flow direction.

- **Simply supported ends** prevent transverse displacement while allowing rotation.
- **Clamped ends** prevent both transverse displacement and rotation.

We used Euler–Bernoulli bending theory for the structure and first-order piston theory for the aerodynamic pressure. The governing equation per unit width is

$$
\rho_s h\,v_{tt} + D\,v_{xxxx} + \alpha\,v_x + \beta\,v_t = 0.
$$

The first two terms describe inertia and bending. The aerodynamic terms depend on the local slope and transverse velocity. The coefficient multiplying the slope is

$$
\alpha = \frac{\gamma p_\infty M_\infty^2}{\sqrt{M_\infty^2-1}}.
$$

At a fixed Mach number, this coefficient increases in proportion to the freestream pressure. Changing pressure at constant density also changes the speed of sound, the flow velocity and the aerodynamic damping coefficient. This explains why the original pressure difference mattered when comparing the panels.

## How we identified flutter

We discretised the panel with cubic Hermite finite elements. Each node has two degrees of freedom, transverse displacement and rotation. We checked the first two natural frequencies against analytical solutions before adding the aerodynamic loads.

### Modal analysis

We swept the Mach number from 1.6 to 5 in increments of 0.001. For each eigenvalue $\lambda = \sigma + i\omega$, the real part gives the growth rate and $|\omega|/(2\pi)$ gives the frequency in hertz.

The first two frequencies approach each other near flutter. To locate the threshold, we tracked where the largest growth rate crossed zero from negative to positive at a nonzero frequency. The nonzero frequency distinguishes flutter from static divergence.

### Newmark time integration

We gave the panel an initial displacement in the shape of its second structural mode and set the initial velocity to zero. We then tracked the displacement one third of the way along the panel.

A fast Fourier transform (FFT) gave the dominant frequency. To estimate the growth rate, we fitted a straight line to the logarithm of the displacement peaks over the second half of the simulation. A positive slope indicates growing oscillations. We refined the Mach increment from 0.1 to 0.005 near each detected transition.

## Numerical checks and limitations

We tested meshes from 2 to 64 elements and retained 16 for the main study. For the simply supported panel at Mach 2.5, halving the time step changed the fitted growth rate by about 0.0018% over a 0.16 s simulation. Extending the simulation to 0.32 s improved agreement with the modal estimate.

Both methods gave similar flutter thresholds, but their frequency and growth-rate estimates were harder to compare below flutter. The FFT picks out one dominant frequency, while modal analysis resolves both branches. When two modes contribute to the signal, beating can also affect the exponential fit.

Both methods use the same linear model. Their agreement supports the numerical calculation of flutter onset. Once deflections become large, the small-perturbation assumption breaks down, so the simulations cannot predict the eventual vibration amplitude or structural failure.

## Run the simulation

Open the repository folder in MATLAB and run the following command in the Command Window.

```matlab
superpaf_fem
```

The function takes no arguments. It prints results in the Command Window and saves files alongside the MATLAB source. Figures are exported as PDFs with display turned off.

| Output | Contents |
|---|---|
| `simply_supported/` | Full analysis at 13,000 Pa |
| `clamped/` | Full analysis at 25,714 Pa |
| `parametric_stability.pdf` | Maximum modal growth rate against Mach number for all four cases |
| `parametric_stability.csv` | Mach numbers and the four growth-rate curves |

Each support folder contains the mode shapes, convergence plots, time histories, FFT spectra and comparisons between methods. Open `flutter_summary.csv` for the critical Mach numbers and frequencies. The detailed results are in `modal_results.csv`, `newmark_results.csv`, `mesh_convergence.csv` and `time_responses.mat`.

### Reproduce the additional Newmark cases

The default run computes all four modal stability curves and runs Newmark for the two original pressure settings. The other two Newmark results in the table come from separate runs.

1. Copy `superpaf_fem.m` into a separate folder to preserve the original outputs.
2. In the copy, set `prs_inf = 25714;` in the `panel_model == 1` block and `prs_inf = 13000;` in the `panel_model == 2` block. Leave `Pressure_list` unchanged.
3. Open that folder in MATLAB and run `superpaf_fem` again. Check each folder's `flutter_summary.csv`. The simply supported case at 25,714 Pa should report `NaN` for the threshold.

Running the function again in the same folder can overwrite earlier results.

## Acknowledgements

We built on the MATLAB teaching code by Angela Vincenti (UPMC, 2009), credited in the source file. The report includes the derivations and references used in this study.
