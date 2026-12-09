# AE370 Group Project 2

## The Objective

Aircraft wings experience bending and vibrations when subjected to external loads during flight. Understanding how different structural properties and loading conditions can affect wing deflection is important for ensuring structural integrity within the wings.

In this project, we will simplify an aircraft wing as a one-dimensional cantilever beam using the Euler–Bernoulli beam equation. We will include a simplified aerodynamic loading model that accounts for vertical gusts, angle of attack, and the influence of wing motion on lift, without explicitly solving the fluid flow.


## The Questions

1. How does the magnitude of an applied load affect the maximum deflection of the wing structure?
2. How does structural damping affect the magnitude and duration of wing oscillations?
3. How does the frequency of gusts influence wing resonance and maximum deflection?
4. How does the angle of attack affect the response of the wing structure?
5. How does spanwise stiffness distribution influence vibration?

## The Equation

We will model the composite wing structure with the damped Euler–Bernoulli beam equation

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

Rather than solving the Navier–Stokes equations for the surrounding flow, we will approximate the lift on each spanwise section using a quasi-steady aerodynamic model:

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

For a first approximation, we will prescribe a sinusoidal vertical gust that is uniform along the span:

$$
U_g(t)=U_0\sin(2\pi ft),
$$

where $U_0$ is the gust velocity amplitude in $\mathrm{m/s}$ and $f$ is the gust frequency in $\mathrm{Hz}$. Varying these parameters allows us to investigate the effects of gust intensity and excitation frequency.

### Spanwise Stiffness Distribution

The effective bending stiffness of the composite wing may vary along its span because of changes in geometry, material properties, or laminate design. We will assume a linear stiffness distribution:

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

This linear, time-dependent PDE with spatially varying coefficients is the equation we will solve numerically. The variable stiffness, cantilever boundary conditions, and forced transient response make a general closed-form solution impractical. Unlike a full bending–torsion aeroelastic model, this approximation cannot predict classical flutter.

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

For the initial simulations, we will assume that the wing starts undeflected and stationary:

$$
w(x,0)=0,\qquad w_t(x,0)=0.
$$

A nonzero steady lift applied at $t=0$ produces a startup transient. For a gust-only study about an already loaded wing, an alternative is to initialize at the static equilibrium deflection with zero velocity and then introduce the gust.

## Equations for Each Research Question

### Question 1: How does the magnitude of an applied load affect maximum deflection?

As a simplified structural test, replace the aerodynamic load with a uniform distributed load applied at $t=0$:

$$
q(x,t)=q_0.
$$

We will vary $q_0$ and observe the maximum deflection of the wing structure over time. For a uniform cantilever beam, the analytical static tip deflection is

$$
w_{\text{tip,static}}=\frac{q_0L^4}{8EI}.
$$

The corresponding static deflection profile is

$$
w_{\text{static}}(x)=\frac{q_0x^2}{24EI}
\left(6L^2-4Lx+x^2\right).
$$

These expressions provide independent validation of the numerical static solution, or of the long-time solution with positive damping. The maximum transient deflection need not equal the static deflection.

**Parameter to vary:** $q_0$ for the structural test, or $U_0$ for the coupled gust-loading model.

**Quantity to measure:** Maximum absolute tip deflection, $\max_{0\leq t\leq t_f}|w(L,t)|$.

### Question 2: How does structural damping affect the magnitude and duration of wing oscillations?

For a constant structural damping coefficient $d(x)=d_0$, the coupled model has total damping

$$
d_{\mathrm{eff}}(x)=d_0+\frac12\rho Vc(x)C_{L_\alpha}.
$$

We will vary $d_0$ while holding the aerodynamic and stiffness parameters constant. To observe decay, we can apply a gust for a finite duration and then set $U_g=0$. The wing will oscillate about its static equilibrium under the remaining steady lift.

**Parameter to vary:** $d_0$.

**Quantities to measure:** Peak oscillation amplitude and settling time after the gust ends, using a fixed tolerance relative to the equilibrium deflection.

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

**Parameter to vary:** $f$ (for example, from $0.2f_1$ to $3f_1$).

**Quantities to measure:** Steady-periodic tip oscillation amplitude, maximum deflection, and frequency of peak response.

### Question 4: How does the angle of attack affect the response of the wing structure?

The steady component of aerodynamic forcing is

$$
q_{\alpha}(x)=\frac12\rho V^2c(x)C_{L_\alpha}\alpha.
$$

We will vary $\alpha$ within the small-angle, attached-flow regime while holding gust and structural parameters constant. In this linear model, angle of attack changes the static equilibrium deflection and startup transient, but not the steady-periodic gust amplitude about equilibrium.

**Parameter to vary:** $\alpha$ (in radians; convert from degrees as needed).

**Quantities to measure:** Mean tip deflection, peak total deflection, and gust-induced oscillation amplitude about the equilibrium.

### Question 5: How does spanwise stiffness distribution influence vibration?

We will vary the stiffness profile

$$
EI(x)=EI_0\left(1-\beta\frac{x}{L}\right)
$$

while keeping $EI_0$, mass distribution, and aerodynamic parameters fixed. The variable-stiffness bending term can also be expanded as

$$
(EIw_{xx})_{xx}
=EI(x)w_{xxxx}-\frac{2EI_0\beta}{L}w_{xxx},
$$

for the chosen linear profile. The spatial derivatives of stiffness must not be omitted when $\beta\neq0$.

**Parameter to vary:** $\beta$ (for example, $0$, $0.25$, $0.50$, and $0.75$).

**Quantities to measure:** Maximum tip deflection, natural frequency, and peak forced-response amplitude.

## The One-Dimensional Numerical Model

For a first implementation, we will define the velocity field $v(x,t)=w_t(x,t)$ and write the second-order PDE as a first-order system:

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

We will discretize $x\in[0,L]$ on a uniform grid with spacing $\Delta x=L/N$. At interior nodes, a centered finite-difference approximation for the bending term is obtained in two stages:

$$
B_i=EI(x_i)\frac{w_{i+1}-2w_i+w_{i-1}}{\Delta x^2},
$$

$$
(EIw_{xx})_{xx}\big|_{x_i}
\approx\frac{B_{i+1}-2B_i+B_{i-1}}{\Delta x^2}.
$$

The interior approximation is second-order accurate in space for smooth solutions. The clamped-root and free-tip conditions require suitable boundary stencils or ghost nodes, which will be derived and tested separately.

After enforcing the boundary conditions, the spatially discretized equations take the matrix form

$$
\mathbf M\ddot{\mathbf w}
+\mathbf D_{\mathrm{eff}}\dot{\mathbf w}
+\mathbf K\mathbf w=\mathbf F(t),
$$

where $\mathbf M$ is the mass matrix, $\mathbf D_{\mathrm{eff}}$ is the effective damping matrix, and $\mathbf K$ represents the variable-stiffness bending operator.

## The Numerical Method

We propose centered finite differences in space and an implicit second-order time-marching method, such as the average-acceleration Newmark method (equivalently, the trapezoidal rule applied to the linear first-order system). An implicit method is attractive because the fourth-order bending operator leads to increasingly restrictive time-step limits for explicit methods as the spatial grid is refined.

We will derive the chosen method, including its accuracy and stability properties, in the framework of the course and implement the time-stepping algorithm ourselves. An external linear-system solver may be used at each time step, but not an external time integrator or method-of-lines package.

We will conduct the following comparisons:

1. **Model A — Structural baseline:** Prescribed uniform loading with no aerodynamic feedback. Validate against the analytical uniform-beam deflection profile.
2. **Model B — Prescribed aerodynamic loading:** Steady angle-of-attack and gust loading without the velocity-dependent aerodynamic damping term.
3. **Model C — Coupled aeroelastic model:** Include the velocity-dependent lift term and variable spanwise stiffness.

Models B and C will use identical structural properties, initial conditions, prescribed gusts, and numerical settings to isolate the effect of aerodynamic damping.

We will verify the implementation against the analytical static solution and a time-dependent manufactured solution or an independently known dynamic solution. We will also perform separate spatial and temporal convergence studies to establish observed convergence rates and choose appropriate values of $\Delta x$ and $\Delta t$. For the research studies, we will vary one physical parameter at a time and compare tip deflection histories, peak deflections, settling times, and frequency-response curves.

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
- All quantities will be expressed in consistent SI units. Physical baseline values, final parameter ranges, and numerical tolerances will be selected before running the simulations.

This formulation extends the original project by incorporating aerodynamic feedback while preserving its main emphasis on wing deflection, damping, resonance, angle of attack, and spanwise stiffness.
