"""Controlled wing experiments. All simulator inputs are SI except angle in degrees."""
from dataclasses import replace

import numpy as np
from integrators import finite_scalar
from wing_model import Beam, Flight, check_grid

AIR = Flight()
BASE = Beam(30.06, 1200., 3.2e9, 500.)
N, DT = 40, .005
TAPERS = (0., .25, .5, .75)
ANGLE = 2.


def model(label, beta=0., damping=BASE.damping):
    if label not in ('A', 'B', 'C'):
        raise ValueError("Expected model A, B or C")
    finite_scalar("structural damping", damping)
    if damping < 0:
        raise ValueError("Structural damping must be nonnegative")
    return replace(BASE, beta=beta, damping=damping+(AIR.feedback if label == 'C' else 0))


def limits(y, n, gust):
    w = np.column_stack((np.zeros(len(y)), y[:, :n]))
    return dict(deflection_ratio=np.max(abs(w))/BASE.length,
                slope=np.max(abs(np.diff(w, axis=1)))*n/BASE.length,
                relative_speed=np.max(abs(gust[:, None]-y[:, n:]))/AIR.speed)


def step_load(q, n=N, dt=DT):
    """Measure the first ten seconds, treating dt as an upper bound."""
    check_grid(n)
    finite_scalar("q", q)
    finite_scalar("dt", dt)
    if dt <= 0:
        raise ValueError("dt must be positive")
    beam = model('A')
    steps = int(np.ceil(10/dt))
    y = beam.simulate(n, 10/steps, np.full(steps+1, q))
    return dict(load=q, static=q*beam.length**4/(8*beam.rigidity),
                peak=np.max(abs(y[:, n-1])), **limits(y, n, np.zeros(steps+1)))


def gust_run(label, f, beta=0., angle=ANGLE, damping=BASE.damping, n=N, dt=DT,
             burst=False, extra=0., archive=None, measure_limits=False):
    """Run model B or C from equilibrium with a continuous or four-cycle gust."""
    if label not in ('B', 'C'):
        raise ValueError("Gust experiments require model B or C")
    check_grid(n)
    finite_scalar("frequency", f)
    finite_scalar("dt", dt)
    finite_scalar("extra", extra)
    if f <= 0 or dt <= 0 or extra < 0:
        raise ValueError("Require positive frequency and dt, and nonnegative extra time")
    beam = model(label, beta, damping)
    if beam.damping == 0:
        raise ValueError("Decay and steady-periodic measurements require positive total damping")
    steady = AIR.steady(angle)
    # Sample complete cycles and avoid sampling only the zeros of the sinusoid.
    per = max(4, int(np.ceil(1/(dt*f))))
    dt = 1/(per*f)
    tail = 12*beam.mass*2/min(BASE.damping, beam.damping) + extra
    cycles = int(np.ceil(tail*f)) + 4
    t = np.arange(cycles*per+1)*dt
    gust = AIR.gust*np.sin(2*np.pi*f*t)
    cutoff = 4*per
    if burst:
        gust[cutoff:] = 0
    equilibrium = beam.equilibrium(n, steady)
    # Write w = equilibrium + u. March u from rest so that roundoff in the
    # steady lift cannot masquerade as vibration, especially for weak gusts.
    y = beam.simulate(n, dt, AIR.feedback*gust)
    excursion = y[:, n-1].copy()
    y[:, :n] += equilibrium
    tip = y[:, n-1]
    result = dict(model=label, beta=beta, angle=angle, damping=damping, f=f,
                  dt=dt, duration=t[-1], peak=np.max(abs(tip)), equilibrium=equilibrium[-1])
    if burst:
        height = np.max(abs(excursion))
        outside = np.flatnonzero(abs(excursion[cutoff:]) > .02*height)
        first = outside[-1]+1 if outside.size else 0
        result.update(excursion=height, settling=first*dt if first < len(t)-cutoff else None)
    else:
        last = excursion[-4*per:].reshape(4, per)
        amps = np.ptp(last, axis=1)/2
        amplitude = amps.mean()
        result.update(amplitude=amplitude, mean=tip[-4*per:].mean(),
                      cycle_change=np.ptp(amps)/amplitude if amplitude else 0.)
    if measure_limits:
        result.update(limits(y, n, gust))
    if archive is not None:
        archive.update(t=t, state=y, gust=gust, x=beam.grid(n), equilibrium=equilibrium)
    return result


def sweep(label, beta, n=N, dt=DT, spacing=.002, center=None, extra=0.):
    """Locate an interior periodic peak, optionally refining around a known center."""
    width = .03 if center is None else .008
    finite_scalar("spacing", spacing)
    if not 1e-6 <= spacing <= width:
        raise ValueError(f"Spacing must be between 0.000001 and {width} Hz")

    def sample(f):
        return gust_run(label, f, beta, n=n, dt=dt, extra=extra, measure_limits=True)

    if center is None:
        coarse = np.round(np.arange(.2, 1.401, .025), 6)
        rows = [sample(f) for f in coarse]
        center = max(rows, key=lambda r:r['amplitude'])['f']
    else:
        finite_scalar("center", center)
        rows = []
    count = int(np.floor(width/spacing))
    local = np.round(center+spacing*np.arange(-count, count+1), 6)
    if local[0] <= 0:
        raise ValueError("Local sweep frequencies must be positive")
    sampled = {r['f'] for r in rows}
    rows.extend(sample(f) for f in local if f not in sampled)
    rows.sort(key=lambda row:row['f'])
    best = max(rows, key=lambda row:row['amplitude'])
    if not rows[0]['f'] < best['f'] < rows[-1]['f']:
        raise ValueError(f"Peak at {best['f']} Hz is on the sweep boundary")
    return rows, best
