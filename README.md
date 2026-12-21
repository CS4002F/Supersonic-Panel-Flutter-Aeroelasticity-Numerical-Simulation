Supersonic Panel Flutter

Master's in Aerodynamics · Sorbonne Université · December 2026

[Project report (PDF)](./Supersonic_Panel_Flutter.pdf) · [MATLAB code](./superpaf_fem.m)

Project overview

When a thin panel vibrates in supersonic airflow, the motion of the panel changes the pressure acting on it. If the flow supplies more energy than the panel loses over each cycle, the oscillations grow and can damage the structure. This interaction between aerodynamic, elastic and inertial forces gives rise to flutter.

We set out to predict when flutter begins and how the end supports affect the stability of the panel. We modelled the panel in MATLAB using finite elements and linear piston theory. We then compared two ways of finding the flutter threshold. Modal analysis tracks the growth rates of the vibration modes, while Newmark time integration shows how the panel responds to a small initial displacement.
What we learned
We expected the stiffer, clamped panel to reach flutter at a higher Mach number. Our first simulations suggested the opposite.

Looking back at the two cases, we realised we had changed both the supports and the freestream pressure. To isolate the effect of the supports, we repeated the comparison at the same pressure. That helped us understand why comparing critical Mach numbers alone can be misleading when the flow conditions differ.

The time histories also made the limits of our linear model clear. We could identify when oscillations started to grow. Once the deflections became large, the small-displacement assumption no longer held, so we could no longer rely on the predicted amplitudes.
Run the simulation
Open the repository folder in MATLAB and run the following command.
superpaf_fem
The function saves figures and data in simply_supported/ and clamped/. It also exports the four modal stability curves to parametric_stability.pdf and parametric_stability.csv.

The default run uses Newmark for the two original cases. To reproduce the additional Newmark cases, swap the two prs_inf values in a separate copy of the code. Run it in a different folder to preserve the original outputs.
Acknowledgements
We built on the MATLAB teaching code by Angela Vincenti (UPMC, 2009), credited in the source file.
