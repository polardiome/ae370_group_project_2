"""Implicit trapezoid for y' = Ay + b(t) r. No external time integrator."""
import numpy as np


def march(A, r, initial, dt, load):
    """Return all states at the supplied equally spaced load samples.

    A constant matrix lets one multi-column linear solve prepare every step.
    The final column gives the response to a unit average load.
    """
    if not np.isfinite(dt) or dt <= 0 or len(load) < 2:
        raise ValueError("Require positive dt and at least two load samples")
    eye = np.eye(len(initial))
    half = dt * A / 2
    step = np.linalg.solve(eye - half, np.column_stack((eye + half, dt*r)))
    transition = np.ascontiguousarray(step[:, :len(initial)])
    response = step[:, len(initial):].T
    states = np.empty((len(load), len(initial)))
    states[0] = initial
    for j, force in enumerate(((load[:-1] + load[1:])/2).reshape(len(load)-1, -1)):
        states[j+1] = transition @ states[j] + force @ response
    if not np.isfinite(states).all():
        raise FloatingPointError("Nonfinite state")
    return states
