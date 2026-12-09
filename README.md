# AE370 Group Project 2

## The Objective

Composite wing structures undergo time-dependent bending under aerodynamic lift. Throughout the various phases of flight, composite wings are designed to flex and bend based on the given lift distributions. Understanding the behavior of the wing structure is important in ensuring aerodynamic performance and structural integrity.

## The Questions

1. What oscillations does the wing structure experience in response to turbulent flows?
2. How does structural damping affect the magnitude and duration of wing oscillations?
3. How does the frequency of gusts influence wing resonance and maximum deflection?
4. How does  the angle of attack affect the response of the wing structure?
5. How does spanwise stiffness distribution influence vibration?

## The Equation

We will model the composite wing structure with the damped Euler-Bernoulli beam equation

$$\begin{equation}
m(x)\frac{\partial^2 w}{\partial t^2}
+d(x)\frac{\partial w}{\partial t}
+\frac{\partial^2}{\partial x^2}
\left(EI(x)\frac{\partial^2 w}{\partial x^2}\right)
=q(x,t)
\end{equation}$$
