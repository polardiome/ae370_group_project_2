"""Regenerate all measurements and report inputs."""
import csv
import json
from dataclasses import asdict
from pathlib import Path
import numpy as np
from studies import AIR, BASE, N, DT, TAPERS, model, gust_run, sweep, step_load
from verification import checks, manufactured, temporal

OUT = Path(__file__).resolve().parent/'results'


def calculate():
    data = dict(convergence=checks(), loads=[step_load(q) for q in (2500, 5000, 7500, 10000)],
                angles=[], decay=[], frequencies=[], peaks=[], refinement=[], stability=[])
    traces = {}
    for a in (0, 1, 2, 3, 4):
        history = {}
        data['angles'].append(gust_run('C', 1., angle=a, archive=history, measure_limits=True))
        if a == 2:
            np.savez_compressed(OUT/'baseline.npz', **history)
    for label, d in [('B', 500), ('C', 100), ('C', 500), ('C', 1000), ('C', 2000)]:
        history = {}
        data['decay'].append(gust_run(label, 1., damping=d, burst=True,
                                      archive=history, measure_limits=True))
        traces[label+str(d)] = history['state'][:, N-1]-history['equilibrium'][-1]
        traces['t'] = history['t']
    np.savez_compressed(OUT/'decay.npz', **traces)
    for label, beta in [('B', 0.)]+[('C', b) for b in TAPERS]:
        print('Sweep', label, beta, flush=True)
        rows, peak = sweep(label, beta)
        data['frequencies'].extend(rows)
        natural = model(label, beta).modes(N)[0][0]/(2*np.pi)
        data['peaks'].append(dict(model=label, beta=beta, natural=natural, f=peak['f'],
                                  amplitude=peak['amplitude'], peak=peak['peak'],
                                  largest=max(r['peak'] for r in rows),
                                  fixed=next(r['amplitude'] for r in rows if r['f']==1)))
        if beta == 0 or beta == .75:
            for name, n, dt, df, extra in [
                    ('base', N, DT, .002, 0), ('coarse grid', N//2, DT, .002, 0),
                    ('fine grid', 2*N, DT, .002, 0), ('half step', N, DT/2, .002, 0),
                    ('fine sweep', N, DT, .001, 0), ('longer', N, DT, .002, 10)]:
                best = peak if name == 'base' else sweep(label, beta, n, dt, df, peak['f'], extra)[1]
                decay = gust_run(label, 1., beta, n=n, dt=dt, burst=True, extra=extra)
                data['refinement'].append(dict(model=label, beta=beta, study=name, n=n,
                    dt_max=dt, df=df, extra=extra, amplitude=best['amplitude'], f=best['f'],
                    peak=best['peak'], settling=decay['settling'], step_peak=step_load(10000,n,dt)['peak']))
    for n in (20, 40, 80):
        for label in ('A', 'B', 'C'):
            beam = model(label, damping=0 if label=='A' else BASE.damping)
            eig = np.linalg.eigvals(beam.system(n))
            z = DT*eig
            data['stability'].append(dict(n=n, model=label, real_max=max(eig.real),
                omega_max=max(abs(eig.imag)), trap=max(abs((1+z/2)/(1-z/2))),
                rk4=max(abs(1+z+z**2/2+z**3/6+z**4/24))))
    return data


def validate(data):
    """Fail before export if an accuracy or measurement check is lost."""
    last = data['convergence'][-1]
    for key in ('space_order', 'time_order'):
        assert abs(last[key]-2) < .1, last
    for row in data['frequencies']:
        assert row['cycle_change'] < .001, row
    for row in data['refinement']:
        if row['study'] == 'base':
            base = row
        else:
            for key in ('amplitude', 'f', 'peak', 'settling', 'step_peak'):
                assert abs(row[key]/base[key]-1) < .01, row
    for row in data['stability']:
        assert row['trap'] < 1+1e-9, row


def main():
    OUT.mkdir(exist_ok=True)
    data = calculate()
    validate(data)
    for name, rows in data.items():
        with (OUT/(name+'.csv')).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    data['settings'] = dict(beam=asdict(BASE), air=asdict(AIR), n=N, dt_max=DT,
                            finer_time=manufactured(128,4096), finer_space=temporal(64,512))
    (OUT/'metrics.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    from figures import export
    export(OUT, data)


if __name__ == '__main__':
    main()
