"""Implicit trapezoid for y' = Ay + r b(t). No external time integrator."""
from numbers import Real

import numpy as np


def finite_scalar(name, value):
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number")


def _array(name, values):
    if np.iscomplexobj(values):
        raise ValueError(f"{name} must be real")
    array = np.asarray(values, dtype=float)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must contain only finite numbers")
    return array


def march(A, r, initial, dt, load):
    """Return states at equally spaced load samples, including the initial state.

    For n states and k load channels, A is (n, n), initial is (n,),
    r is (n, k) and load is (samples, k). For one channel, r and load
    may be vectors. A single multi-column solve prepares every step.
    """
    finite_scalar("dt", dt)
    if dt <= 0:
        raise ValueError("dt must be positive")
    initial = _array("initial", initial)
    A = _array("A", A)
    r = _array("r", r)
    load = _array("load", load)
    n = initial.size
    if initial.ndim != 1 or n == 0 or A.shape != (n, n):
        raise ValueError("initial must be a nonempty vector and A a matching square matrix")
    if r.ndim == 1:
        r = r[:, None]
    if load.ndim == 1:
        load = load[:, None]
    if r.ndim != 2 or r.shape[0] != n or not r.shape[1]:
        raise ValueError("r must have one row per state and at least one load channel")
    if load.ndim != 2 or load.shape[0] < 2 or load.shape[1] != r.shape[1]:
        raise ValueError("load must have at least two samples and one column per channel")

    eye = np.eye(n)
    half = dt * A / 2
    step = np.linalg.solve(eye - half, np.column_stack((eye + half, dt*r)))
    transition = np.ascontiguousarray(step[:, :n])
    response = step[:, n:].T
    states = np.empty((len(load), n))
    states[0] = initial
    for j, force in enumerate((load[:-1] + load[1:])/2):
        states[j+1] = transition @ states[j] + force @ response
    if not np.isfinite(states).all():
        raise FloatingPointError("Nonfinite state")
    return states
