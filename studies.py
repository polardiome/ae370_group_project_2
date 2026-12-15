"""Controlled wing experiments. All simulator inputs are SI except angle in degrees."""
from dataclasses import replace
import numpy as np
from wing_model import Beam, Flight

AIR = Flight()
BASE = Beam(30.06, 1200., 3.2e9, 500.)
N, DT = 40, .005
TAPERS = (0., .25, .5, .75)
ANGLE = 2.


def model(label, beta=0., damping=BASE.damping):
    if label not in ('A', 'B', 'C'):
        raise ValueError(label)
    return replace(BASE, beta=beta, damping=damping+(AIR.feedback if label == 'C' else 0))


def limits(y, n, gust):
    w = np.column_stack((np.zeros(len(y)), y[:, :n]))
    return dict(deflection_ratio=np.max(abs(w))/BASE.length,
                slope=np.max(abs(np.diff(w, axis=1)))*n/BASE.length,
                relative_speed=np.max(abs(gust[:, None]-y[:, n:]))/AIR.speed)


def step_load(q, n=N, dt=DT):
    beam = model('A')
    t = np.arange(round(10/dt)+1)*dt
    y = beam.simulate(n, dt, np.full(len(t), q))
    return dict(load=q, static=q*beam.length**4/(8*beam.rigidity),
                peak=max(abs(y[:, n-1])), **limits(y, n, np.zeros_like(t)))


def gust_run(label, f, beta=0., angle=ANGLE, damping=BASE.damping, n=N, dt=DT,
             burst=False, extra=0., archive=None, measure_limits=False):
    beam = model(label, beta, damping)
    # Align the time grid with complete cycles. Use at least 12 decay times.
    per = int(np.ceil(1/(dt*f)-1e-10))
    dt = 1/(per*f)
    tail = 12*beam.mass*2/min(BASE.damping, beam.damping) + extra
    cycles = int(np.ceil(tail*f)) + 4
    t = np.arange(cycles*per+1)*dt
    gust = AIR.gust*np.sin(2*np.pi*f*t)
    cutoff = 4*per
    if burst:
        gust[cutoff:] = 0
    steady = AIR.steady(angle)
    equilibrium = beam.equilibrium(n, steady)
    y = beam.simulate(n, dt, steady+AIR.feedback*gust, equilibrium)
    tip = y[:, n-1]
    excursion = tip-equilibrium[-1]
    result = dict(model=label, beta=beta, angle=angle, damping=damping, f=f,
                  dt=dt, duration=t[-1], peak=max(abs(tip)), equilibrium=equilibrium[-1])
    if burst:
        height = max(abs(excursion))
        outside = np.flatnonzero(abs(excursion[cutoff:]) > .02*height)
        first = outside[-1]+1 if outside.size else 0
        result.update(excursion=height, settling=first*dt if first < len(t)-cutoff else None)
    else:
        last = excursion[-4*per:].reshape(4, per)
        amps = np.ptp(last, axis=1)/2
        result.update(amplitude=amps.mean(), mean=tip[-4*per:].mean(),
                      cycle_change=np.ptp(amps)/amps.mean())
    if measure_limits:
        result.update(limits(y, n, gust))
    if archive is not None:
        archive.update(t=t, state=y, gust=gust, x=beam.grid(n), equilibrium=equilibrium)
    return result


def sweep(label, beta, n=N, dt=DT, spacing=.002, center=None, extra=0.):
    if center is None:
        coarse = np.round(np.arange(.2, 1.401, .025), 6)
        rows = [gust_run(label, f, beta, n=n, dt=dt, measure_limits=True) for f in coarse]
        center = max(rows, key=lambda r:r['amplitude'])['f']
        width = .03
    else:
        rows = []
        width = .008
    local = np.round(center+spacing*np.arange(-round(width/spacing), round(width/spacing)+1), 6)
    rows.extend(gust_run(label, f, beta, n=n, dt=dt, extra=extra,
                         measure_limits=True) for f in local if not any(r["f"] == f for r in rows))
    rows.sort(key=lambda row:row['f'])
    best = max(rows, key=lambda row:row['amplitude'])
    assert rows[0]['f'] < best['f'] < rows[-1]['f']
    return rows, best
