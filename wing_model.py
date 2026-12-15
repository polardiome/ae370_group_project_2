"""Cantilever on nodes 1,...,n. The clamped displacement is omitted."""
from dataclasses import dataclass
import numpy as np
from integrators import march


@dataclass(frozen=True)
class Beam:
    length: float
    mass: float
    rigidity: float
    damping: float
    beta: float = 0.

    def grid(self, n):
        return np.linspace(0., self.length, n+1)[1:]

    def stiffness(self, n):
        """Apply a second difference twice with root and tip ghost values."""
        if n < 3 or not 0 <= self.beta < 1 or min(self.mass, self.length, self.rigidity) <= 0:
            raise ValueError("Invalid beam or grid")
        h = self.length/n
        # Each column is a unit displacement at one free node.
        w = np.eye(n)
        extended = np.vstack((w[0], np.zeros(n), w))
        curvature = np.diff(extended, n=2, axis=0)/h**2
        EI = self.rigidity*(1 - self.beta*np.arange(n)/n)
        moment = EI[:, None]*curvature
        extended_moment = np.vstack((moment, np.zeros(n), moment[-1]))
        return np.diff(extended_moment, n=2, axis=0)/h**2

    def equilibrium(self, n, load):
        return np.linalg.solve(self.stiffness(n), np.full(n, load))

    def system(self, n):
        eye = np.eye(n)
        return np.block([[np.zeros_like(eye), eye],
                         [-self.stiffness(n)/self.mass, -self.damping*eye/self.mass]])

    def modes(self, n):
        # Weight the tip by half a cell to obtain a symmetric eigenproblem.
        s = np.ones(n)
        s[-1] = np.sqrt(.5)
        lam, vectors = np.linalg.eigh(s[:, None]*self.stiffness(n)/s/self.mass)
        return np.sqrt(lam), vectors/s[:, None]

    def simulate(self, n, dt, load, start=None):
        initial = np.zeros(2*n)
        if start is not None:
            initial[:n] = start
        r = np.r_[np.zeros(n), np.ones(n)/self.mass]
        return march(self.system(n), r, initial, dt, np.asarray(load, dtype=float))


def static_profile(x, L, EI, q):
    return q*x**2*(6*L**2-4*L*x+x**2)/(24*EI)


def tapered_profile(x):
    return -x**3/6+x*np.log(2)+(2-x)*np.log(2-x)+x-2*np.log(2)


@dataclass(frozen=True)
class Flight:
    speed: float = 250.
    density: float = .365
    chord: float = 5.
    lift_slope: float = 5.
    gust: float = .5

    @property
    def feedback(self):
        return .5*self.density*self.speed*self.chord*self.lift_slope

    def steady(self, degrees):
        return self.feedback*self.speed*np.deg2rad(degrees)
