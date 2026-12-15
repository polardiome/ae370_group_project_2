"""Independent reference problems and measured orders."""
from numbers import Integral

import numpy as np
from wing_model import Beam, static_profile, tapered_profile
from integrators import march


def harmonic_tip(beam, n, frequency, load_amplitude):
    """Continuous-time periodic tip amplitude for the discretized beam.

    Substituting w = Re(u exp(i omega t)) turns the forced beam equation
    into a complex linear solve, independent of the trapezoidal march.
    """
    omega = 2*np.pi*frequency
    shift = 1j*omega*beam.damping - omega**2*beam.mass
    dynamic = beam.stiffness(n) + shift*np.eye(n)
    return abs(np.linalg.solve(dynamic, np.full(n, load_amplitude))[-1])


def _check_steps(steps):
    if not isinstance(steps, Integral) or isinstance(steps, bool) or steps <= 0:
        raise ValueError("steps must be a positive integer")


def manufactured(n, steps):
    # w = p(x)*(1-cos(4t)), p'''' = 1 on [0,1], m=EI=1, d=0.4.
    _check_steps(steps)
    beam = Beam(1, 1, 1, .4)
    p = static_profile(beam.grid(n), 1, 1, 1)
    t = np.linspace(0, 1, steps+1)
    a = 1-np.cos(4*t)
    load = np.column_stack((a, 16*np.cos(4*t)+1.6*np.sin(4*t)))
    r = np.zeros((2*n, 2))
    r[n:, 0] = 1
    r[n:, 1] = p
    y = march(beam.system(n), r, np.zeros(2*n), 1/steps, load)
    error = y[:, :n]-a[:, None]*p
    return np.max(np.linalg.norm(error, axis=1))/np.sqrt(n), np.max(abs(error[:, -1]))


def temporal(n, steps):
    # Exact solution of the spatial IVP for an undamped first mode.
    _check_steps(steps)
    beam = Beam(1, 1, 1, 0)
    freq, modes = beam.modes(n)
    initial = modes[:, 0]/modes[-1, 0]
    t = np.linspace(0, 2*np.pi/freq[0], steps+1)
    y = beam.simulate(n, t[1], np.zeros(len(t)), initial)
    err = y[:, :n] - np.cos(freq[0]*t[:, None])*initial
    return np.max(np.linalg.norm(err, axis=1))/np.sqrt(n), np.max(abs(err[:, -1]))


def checks():
    rows = []
    for n in (8, 16, 32, 64, 128):
        beam = Beam(1, 1, 1, 0)
        x = beam.grid(n)
        uniform = beam.equilibrium(n, 1)-static_profile(x, 1, 1, 1)
        taper = Beam(1, 1, 1, 0, .5).equilibrium(n, 1)-tapered_profile(x)
        omega = beam.modes(n)[0]
        spatial, tip = manufactured(n, 2048)
        time, time_tip = temporal(32, 4*n)
        rows.append(dict(n=n, static_max=max(abs(uniform)), tapered_max=max(abs(taper)),
                         static_tip=abs(uniform[-1]), tapered_tip=abs(taper[-1]),
                         space=spatial, space_tip=tip, steps=4*n, time=time, time_tip=time_tip,
                         space_order=np.log2(rows[-1]['space']/spatial) if rows else None,
                         time_order=np.log2(rows[-1]['time']/time) if rows else None,
                         omega1=omega[0], omega_max=omega[-1], rk4_limit=np.sqrt(8)/omega[-1]))
    return rows
