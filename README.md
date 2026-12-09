# AE370 Group Project 2

## The Objective

Aircraft wings experience bending and vibrations when subjected to external loads during flight. Understanding how different structural properties and loading conditions can affect wing deflection is important for ensuring structural integrity within the wings.

In this project, we will simplify an aircraft wing as a one-dimensional cantilever beam using the Euler–Bernoulli beam equation.


## The Questions

1. How does the magnitude of an applied load affect the maximum deflection of the wing structure?
2. How does structural damping affect the magnitude and duration of wing oscillations?
3. How does the frequency of gusts influence wing resonance and maximum deflection?
4. How does the angle of attack affect the response of the wing structure?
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


\subsection{Question 1: How does the magnitude of an applied load affect maximum deflection?}

Assume a uniform distributed load:

\begin{equation}
    q(x,t) = q_0
\end{equation}

We will vary $q_0$ and observe the maximum deflection 
of the wing structure over time.

For a uniform cantilever beam, the analytical static 
tip deflection is given by

\begin{equation}
    w_{\text{tip}} = \frac{q_0 L^4}{8EI}
\end{equation}

This analytical equation can also be used to validate 
the numerical method by comparing the numerical static 
tip deflection with the analytical solution.

\textbf{Parameter to vary:} $q_0$

\textbf{Quantity to measure:} Maximum tip deflection.

