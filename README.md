# AE370 Group Project 2

This project simulates the bending of a cantilever wing under a sudden load or a vertical gust. The [technical report](report/main.pdf) explains the derivation, numerical checks and results. The physical parameters are illustrative.

## Run the project

Use Python 3.12 or newer with the pinned NumPy and Matplotlib versions. From the repository root on macOS or Linux, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python wing_project.py --out run-results
```

On Windows, create the environment with `py -m venv .venv` and activate it in PowerShell with `.venv\Scripts\Activate.ps1`. The simulation and plots run without a graphical display.

- Use `python wing_project.py` to refresh [results](results/) for the report. The script stages the measurements and plots in a temporary directory. It replaces individual output files only after all experiments, validation and plotting succeed.
- Use `python figures.py` to redraw the figures and LaTeX inputs from the existing `results/metrics.json` and `results/decay.npz`.
- To rebuild the report with Tectonic installed, run `tectonic report/main.tex` from the repository root. With a TeX Live or MacTeX install instead, run `latexmk -pdf main.tex` inside `report/`. The report reads `results/` even if you used a separate directory for a trial run. The report describes the 21-test suite and the harmonic response check across 400 cases.

The [experiment definitions](studies.py) use 40 spatial intervals and a maximum step of 0.005 s. Gust runs shorten the step to fit whole cycles, with at least four samples per cycle. This minimum prevents sampling only zero crossings. Check convergence when changing the time step or frequency range.

### Repository layout

| Path | Purpose |
| --- | --- |
| [`wing_model.py`](wing_model.py) | Beam and flight parameters, the finite-difference stiffness operator and natural modes |
| [`integrators.py`](integrators.py) | Trapezoidal time marching (the numerical method) |
| [`verification.py`](verification.py) | Analytical, manufactured-solution and free-vibration convergence checks |
| [`studies.py`](studies.py) | Experiment definitions for the five research questions |
| [`wing_project.py`](wing_project.py) | Runs every study, validates the results and writes `results/` |
| [`figures.py`](figures.py) | Plots, LaTeX table rows and report values from the recorded results |
| [`tests/`](tests/) | Unit tests for the solver, physics and robustness |
| [`report/`](report/) | LaTeX source and the compiled [report PDF](report/main.pdf) |

### Reading the output

- `metrics.json` contains every measurement and the baseline settings. The CSV files contain one table per study. Small floating-point differences across numerical libraries are expected.
- `baseline.npz` stores time `t`, free-node positions `x`, gust velocity `gust`, static displacement `equilibrium` and the full `state`. Each row of `state` contains the displacements at the free nodes followed by their velocities. The tip displacement is column `len(x) - 1`.
- `decay.npz` stores a shared time vector and tip offsets from equilibrium keyed by model and structural damping, such as `B500` and `C500`.
- The PDF and PNG plots, LaTeX table rows and `values.tex` are generated from the recorded experiments.

## The Objective

Aircraft wings experience bending and vibrations when subjected to external loads during flight. Understanding how different structural properties and loading conditions can affect wing deflection is important for ensuring structural integrity within the wings.

We represent the wing as a one-dimensional Euler–Bernoulli cantilever beam. A quasi-steady lift model accounts for vertical gusts, angle of attack and wing motion without solving the flow field.


## The Questions

1. How does the magnitude of an applied load affect the maximum deflection of the wing structure?
2. How does structural damping affect the magnitude and duration of wing oscillations?
3. How does the frequency of gusts influence wing resonance and maximum deflection?
4. How does the angle of attack affect the response of the wing structure?
5. How does spanwise stiffness distribution influence vibration?

## The Equation

We model the composite wing structure with the damped Euler–Bernoulli beam equation

$$
m(x)\frac{\partial^2 w}{\partial t^2}
+d(x)\frac{\partial w}{\partial t}
+\frac{\partial^2}{\partial x^2}
\left(EI(x)\frac{\partial^2 w}{\partial x^2}\right)
=q(x,t),
$$

where $x\in[0,L]$ is the spanwise coordinate measured from the fixed wing root, $t$ is time, and $w(x,t)$ is the upward vertical deflection. The parameters are

| Parameter | Description | SI units |
| --- | --- | --- |
| $L$ | Wing semispan (beam length) | $\mathrm{m}$ |
| $m(x)$ | Mass per unit span | $\mathrm{kg/m}$ |
| $d(x)$ | Structural viscous damping per unit span | $\mathrm{N\,s/m^2}$ |
| $EI(x)$ | Effective composite bending stiffness | $\mathrm{N\,m^2}$ |
| $q(x,t)$ | Distributed transverse aerodynamic load | $\mathrm{N/m}$ |

For compactness, subscripts denote partial derivatives, so $w_{tt}=\partial^2w/\partial t^2$ and $(EIw_{xx})_{xx}=\partial^2(EIw_{xx})/\partial x^2$.

### Aerodynamic Loading

We approximate the lift on each spanwise section using a quasi-steady aerodynamic model.

$$
q(x,t)=\frac12\rho V^2c(x)C_L(x,t),
$$

where $\rho$ is air density, $V$ is the freestream speed, $c(x)$ is the local chord length, and $C_L$ is the sectional lift coefficient. Multiplying the dynamic pressure by the local chord gives a force per unit span rather than a total force. This is how the aerodynamic model interfaces with the one-dimensional beam.

For small angles of attack, assuming zero lift at zero incidence,

$$
C_L(x,t)=C_{L_\alpha}\alpha_{\mathrm{eff}}(x,t),
$$

where $C_{L_\alpha}$ is the sectional lift-curve slope (per radian). A vertical gust and the motion of the wing change the relative airflow experienced by each section:

$$
\begin{aligned}
\alpha_{\mathrm{eff}}(x,t)
&=\alpha+\tan^{-1}\left(\frac{U_g(t)-w_t(x,t)}{V}\right)\\
&\approx\alpha+\frac{U_g(t)-w_t(x,t)}{V}.
\end{aligned}
$$

Here, $\alpha$ is the prescribed geometric angle of attack in radians and $U_g(t)$ is the upward gust velocity. Upward wing motion decreases the relative upward airflow and therefore reduces the effective angle of attack. The approximation assumes $|U_g-w_t|\ll V$.

Substituting the effective angle of attack into the lift expression gives

$$
\boxed{
q(x,t)=\frac12\rho V^2c(x)C_{L_\alpha}
\left(\alpha+\frac{U_g(t)-w_t(x,t)}{V}\right).
}
$$

This provides simplified two-way aeroelastic feedback: aerodynamic lift causes the wing to deform, while the velocity of the deforming wing modifies the aerodynamic lift. No separate fluid PDE is solved.

### Gust Loading

We prescribe a sinusoidal vertical gust that is uniform along the span.

$$
U_g(t)=U_0\sin(2\pi ft),
$$

where $U_0$ is the gust velocity amplitude in $\mathrm{m/s}$ and $f$ is the gust frequency in $\mathrm{Hz}$. The frequency sweep fixes $U_0$ at 0.5 m/s.

### Spanwise Stiffness Distribution

The effective bending stiffness of the composite wing may vary along its span because of changes in geometry, material properties, or laminate design. We assume a linear stiffness distribution:

$$
EI(x)=EI_{\mathrm{root}}+
\left(EI_{\mathrm{tip}}-EI_{\mathrm{root}}\right)\frac{x}{L}.
$$

Defining the nondimensional stiffness variation parameter

$$
\beta=1-\frac{EI_{\mathrm{tip}}}{EI_{\mathrm{root}}},
$$

we obtain

$$
\boxed{EI(x)=EI_0\left(1-\beta\frac{x}{L}\right),\qquad 0\leq\beta<1,}
$$

where $EI_0=EI_{\mathrm{root}}>0$. The case $\beta=0$ corresponds to uniform stiffness, while increasing $\beta$ reduces stiffness toward the tip. This is an assumed effective stiffness profile, not a detailed composite laminate model.

## The Coupled Governing PDE

Substituting the aerodynamic load into the structural equation gives

$$
mw_{tt}+dw_t+(EIw_{xx})_{xx}
=\frac12\rho V^2cC_{L_\alpha}
\left(\alpha+\frac{U_g-w_t}{V}\right).
$$

Expanding the right-hand side,

$$
mw_{tt}+dw_t+(EIw_{xx})_{xx}
=\frac12\rho V^2cC_{L_\alpha}
\left(\alpha+\frac{U_g}{V}\right)
-\frac12\rho VcC_{L_\alpha}w_t.
$$

Moving the velocity-dependent aerodynamic term to the left-hand side yields the final governing PDE:

$$
\boxed{
\begin{aligned}
m(x)w_{tt}
&+\left(d(x)+\frac12\rho Vc(x)C_{L_\alpha}\right)w_t\\
&+(EI(x)w_{xx})_{xx}\\
&=\frac12\rho V^2c(x)C_{L_\alpha}
\left(\alpha+\frac{U_g(t)}{V}\right).
\end{aligned}
}
$$

The total effective damping coefficient is

$$
d_{\mathrm{eff}}(x)=d(x)+\frac12\rho Vc(x)C_{L_\alpha}.
$$

The second term represents aerodynamic damping. For a positive lift-curve slope, it opposes vertical wing motion. The right-hand side consists of the steady lift due to angle of attack and the oscillating lift due to the gust.

This linear, time-dependent PDE with spatially varying coefficients is the equation we solve numerically. The variable stiffness, cantilever boundary conditions, and forced transient response make a general closed-form solution impractical. Unlike a full bending–torsion aeroelastic model, this approximation cannot predict classical flutter.

### Boundary Conditions

The wing is modeled as a cantilever beam fixed at $x=0$ and free at $x=L$.

At the fixed root, displacement and slope are zero:

$$
w(0,t)=0,\qquad w_x(0,t)=0.
$$

At the free tip, bending moment and transverse shear are zero (assuming no concentrated tip force or moment):

$$
\left.EI(x)w_{xx}(x,t)\right|_{x=L}=0,
$$

$$
\left.\frac{\partial}{\partial x}
\left(EI(x)w_{xx}(x,t)\right)\right|_{x=L}=0.
$$

### Initial Conditions

For the step-load study (model A), the wing starts undeflected and stationary.

$$
w(x,0)=0,\qquad w_t(x,0)=0.
$$

For the gust studies (models B and C), the wing starts at its static equilibrium under steady lift, with zero velocity. We solve for displacement relative to that equilibrium and add the static shape back to obtain the total displacement. This keeps the gust response independent of roundoff in the steady lift.

## Equations for Each Research Question

### Question 1: How does the magnitude of an applied load affect maximum deflection?

As a simplified structural test, replace the aerodynamic load with a uniform distributed load applied at $t=0$:

$$
q(x,t)=q_0.
$$

We vary $q_0$ and observe the maximum deflection of the wing structure over time. For a uniform cantilever beam, the analytical static tip deflection is

$$
w_{\text{tip,static}}=\frac{q_0L^4}{8EI}.
$$

The corresponding static deflection profile is

$$
w_{\text{static}}(x)=\frac{q_0x^2}{24EI}
\left(6L^2-4Lx+x^2\right).
$$

These expressions provide independent validation of the numerical static solution, or of the long-time solution with positive damping. The maximum transient deflection need not equal the static deflection.

**Parameter to vary:** $q_0$ from 2.5 to 10 kN/m over a 10 s run.

**Quantity to measure:** Maximum absolute tip deflection, $\max_{0\leq t\leq t_f}|w(L,t)|$.

### Question 2: How does structural damping affect the magnitude and duration of wing oscillations?

For a constant structural damping coefficient $d(x)=d_0$, the coupled model has total damping

$$
d_{\mathrm{eff}}(x)=d_0+\frac12\rho Vc(x)C_{L_\alpha}.
$$

We vary $d_0$ while holding the aerodynamic and stiffness parameters constant. We stop a 1 Hz gust after four cycles and keep the steady lift in place.

**Parameter to vary:** $d_0$ = 100, 500, 1000 and 2000 $\mathrm{N\,s/m^2}$ in model C.

**Quantities to measure:** The largest absolute departure from equilibrium over the whole run, and the settling time. Settling time runs from gust cutoff to the first sample after which all remaining offsets stay within 2% of that maximum departure.

### Question 3: How does the frequency of gusts influence wing resonance and maximum deflection?

The prescribed gust produces a sinusoidal forcing component

$$
q_{\mathrm{gust}}(x,t)=\frac12\rho Vc(x)C_{L_\alpha}U_0\sin(2\pi ft).
$$

For a uniform, undamped cantilever beam with constant mass per unit span $m_0$, the first natural frequency is

$$
f_1=\frac{1.875104^2}{2\pi L^2}\sqrt{\frac{EI_0}{m_0}}.
$$

This provides a reference frequency for choosing a gust-frequency sweep. For the variable-stiffness model, natural frequencies can be estimated numerically from the undamped spatially discretized equations. Damping may shift or suppress the peak forced response.

**Parameter to vary:** $f$ from 0.20 to 1.40 Hz at 0.025 Hz spacing, with a local sweep at 0.002 Hz spacing around the largest response.

**Quantities to measure:** Periodic amplitude (the average half peak-to-peak range of the last four complete cycles), the largest absolute tip displacement over the entire run, and the frequency with the largest periodic amplitude.

### Question 4: How does the angle of attack affect the response of the wing structure?

The steady component of aerodynamic forcing is

$$
q_{\alpha}(x)=\frac12\rho V^2c(x)C_{L_\alpha}\alpha.
$$

We vary $\alpha$ within the small-angle, attached-flow regime while holding gust and structural parameters constant. With equilibrium initialization, changing the angle shifts the mean deflection while the gust amplitude stays constant.

**Parameter to vary:** $\alpha$ from $0^\circ$ to $4^\circ$. The code accepts degrees and converts to radians.

**Quantities to measure:** Mean tip deflection, peak total deflection, and gust-induced oscillation amplitude about the equilibrium.

### Question 5: How does spanwise stiffness distribution influence vibration?

We vary the stiffness profile

$$
EI(x)=EI_0\left(1-\beta\frac{x}{L}\right)
$$

while keeping $EI_0$, mass distribution, and aerodynamic parameters fixed. The variable-stiffness bending term can also be expanded as

$$
(EIw_{xx})_{xx}
=EI(x)w_{xxxx}-\frac{2EI_0\beta}{L}w_{xxx},
$$

for the chosen linear profile. The spatial derivatives of stiffness must not be omitted when $\beta\neq0$.

**Parameter to vary:** $\beta$ = 0, 0.25, 0.50 and 0.75.

**Quantities to measure:** Maximum tip deflection, natural frequency, and peak forced-response amplitude.

## The One-Dimensional Numerical Model

We define the velocity field $v(x,t)=w_t(x,t)$ and write the second-order PDE as a first-order system:

$$
\begin{aligned}
w_t&=v,\\
v_t&=\frac{1}{m(x)}
\left[F(x,t)-d_{\mathrm{eff}}(x)v-(EI(x)w_{xx})_{xx}\right],
\end{aligned}
$$

where

$$
F(x,t)=\frac12\rho V^2c(x)C_{L_\alpha}
\left(\alpha+\frac{U_g(t)}{V}\right).
$$

We discretize $x\in[0,L]$ on a uniform grid with spacing $\Delta x=L/N$. At interior nodes, a centered finite-difference approximation for the bending term is obtained in two stages:

$$
B_i=EI(x_i)\frac{w_{i+1}-2w_i+w_{i-1}}{\Delta x^2},
$$

$$
(EIw_{xx})_{xx}\big|_{x_i}
\approx\frac{B_{i+1}-2B_i+B_{i-1}}{\Delta x^2}.
$$

The interior approximation is second-order accurate in space for smooth solutions. The ghost values $w_{-1}=w_1$ and $B_{N+1}=B_{N-1}$ impose zero slope at the root and zero shear at the tip. We also set $w_0=0$ and $B_N=0$.

After enforcing the boundary conditions, the spatially discretized equations take the matrix form

$$
\mathbf M\ddot{\mathbf w}
+\mathbf D_{\mathrm{eff}}\dot{\mathbf w}
+\mathbf K\mathbf w=\mathbf F(t),
$$

where $\mathbf M$ is the mass matrix, $\mathbf D_{\mathrm{eff}}$ is the effective damping matrix, and $\mathbf K$ represents the variable-stiffness bending operator.

## The Numerical Method

We use centered finite differences in space and the implicit trapezoidal rule in time. The fourth-order bending operator makes explicit time-step limits increasingly restrictive as the grid is refined. For a fixed step, [the integrator](integrators.py) uses one NumPy linear solve to prepare the state transition and forcing response. Each subsequent step applies these to the current state and the average of the endpoint loads.

We compare three models:

1. **Model A — Structural baseline:** Prescribed uniform loading with no aerodynamic feedback. Validate against the analytical uniform-beam deflection profile.
2. **Model B — Prescribed aerodynamic loading:** Steady angle-of-attack and gust loading without the velocity-dependent aerodynamic damping term.
3. **Model C — Coupled aeroelastic model:** Include the velocity-dependent lift term and variable spanwise stiffness.

Matched runs of models B and C use identical structural properties, initial conditions, prescribed gusts, and numerical settings to isolate the effect of aerodynamic damping.

[Verification](verification.py) compares static deflections with analytical profiles for uniform and tapered beams. A manufactured motion tests spatial accuracy, and undamped free vibration of a discrete eigenmode isolates temporal error. The full run checks for second-order convergence, stability, settled periodic amplitudes and changes below 1% under refinement. For every frequency and angle case, a separate frequency-domain solve checks the time-marched amplitude to within 1%. This comparison tests the time integration and measurement on the same spatial grid.

## The Assumptions

- The wing is represented as a slender, one-dimensional cantilever beam undergoing small transverse deflections and rotations.
- The composite structure is represented by effective linear bending stiffness and mass per unit span; individual laminate plies and bending–torsion coupling are not resolved.
- Structural damping is modeled as a distributed linear viscous damping force.
- Euler–Bernoulli theory neglects transverse shear deformation and rotary inertia.
- Aerodynamics are approximated using quasi-steady sectional lift theory with small angles of attack, attached flow, and zero lift at zero incidence.
- Freestream velocity and density are constant within each simulation. Gust velocity is prescribed and uniform along the span.
- Wing velocity changes the effective angle of attack, but the flow field, wake dynamics, finite-span aerodynamic interactions, and torsional motion are not explicitly solved.
- The frequency-response results are most applicable when the reduced frequency $k=\pi fc/V$ is small. High-frequency unsteady aerodynamic effects and classical flutter are outside the scope of this model.
- Gravitational loading and other external loads are omitted; deflection is measured from the chosen unloaded reference configuration.
- All physical quantities use SI units except for angle inputs in degrees.

This formulation extends the original project by incorporating aerodynamic feedback while preserving its main emphasis on wing deflection, damping, resonance, angle of attack, and spanwise stiffness.
