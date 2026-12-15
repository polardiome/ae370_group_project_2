"""Figures and LaTeX inputs generated from the recorded experiments."""
import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR', str(Path(__file__).resolve().parent/'.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


@plt.rc_context()
def export(out, data):
    colors = ['#154a77', '#bd4824', '#007967', '#754493', '#976209']
    # Figures are drawn at their printed width (6.25 in) so text keeps its size in the report.
    plt.rcParams.update({'font.size':9, 'axes.grid':True, 'grid.alpha':.22,
                         'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.prop_cycle':plt.cycler(color=colors), 'legend.fontsize':7.5,
                         'figure.constrained_layout.use':True})

    def save(fig, name):
        try:
            fig.savefig(out/(name+'.pdf'), metadata={'CreationDate': None})
            fig.savefig(out/(name+'.png'), dpi=180)
        finally:
            plt.close(fig)

    def series(key, field):
        return np.array([row[field] for row in data[key]])

    fig, a = plt.subplots(figsize=(6.25,1.3))
    a.set(xlim=(-.8,11.3), ylim=(-1.2,2.25))
    a.axis('off')
    a.plot([0,0],[-.65,1.7],lw=5,color=colors[0])
    a.plot([0,10],[0,0],ls='--',color='0.5')
    x = np.linspace(0,10,101)
    a.plot(x,.01*x**2,color=colors[0],lw=3)
    for j in range(1,10):
        z = .01*j**2
        a.annotate('',(j,z+.9),(j,z+.04),arrowprops=dict(arrowstyle='->',color=colors[2]))
    a.text(3,1.58,'Distributed lift  q(x,t)',color=colors[2])
    a.annotate('',(10.15,1),(10.15,0),arrowprops=dict(arrowstyle='<->',color=colors[1]))
    a.text(10.25,.45,'w(L,t)',color=colors[1])
    a.text(-.1,-.8,'Clamped root',ha='left',va='top')
    a.text(10,-.8,'Free tip',ha='center',va='top')
    a.annotate('Span coordinate  x',(8,-.58),(3,-.58),va='center',arrowprops=dict(arrowstyle='->'))
    save(fig,'beam')

    fig, ax = plt.subplots(1,2,figsize=(6.25,2.3))
    for axis, field, err, title, label in zip(ax, ['n','steps'], ['space','time'],
            ['Manufactured motion','Free vibration'], ['Spatial intervals','Steps per period']):
        x = series('convergence',field)
        y = series('convergence',err)
        slope, intercept = np.polyfit(np.log(x), np.log(y), 1)
        axis.loglog(x, y, 'o', mfc='white', mew=1.5, zorder=3, label='Measured error')
        axis.loglog(x, np.exp(intercept)*x**slope, color=colors[0],
                    label=f'Fitted slope = {slope:.3f}')
        axis.loglog(x, .52*y[-1]*(x[-1]/x)**2, '--',label='Expected slope = −2')
        axis.set(title=title,xlabel=label,ylabel='Maximum grid norm')
        axis.set_xticks(x, x)
        axis.minorticks_off()
        axis.legend()
    save(fig,'convergence')

    fig,(a,b) = plt.subplots(1,2,figsize=(6.25,2.2))
    for key, field, name in [('peak','o-','Peak after step'),('static','s--','Static solution')]:
        a.plot(series('loads','load')/1000,series('loads',key),field,label=name)
    a.set(title='Sudden uniform loading',xlabel='Load (kN/m)',ylabel='Tip deflection (m)')
    for key, field, name in [('peak','o-','Total peak'),('mean','s--','Mean'),('amplitude','^-','Gust amplitude')]:
        b.plot(series('angles','angle'),series('angles',key),field,label=name)
    b.set(title='Steady lift plus a 1 Hz gust',xlabel='Angle of attack (degrees)',ylabel='Tip response (m)')
    a.legend()
    b.legend()
    save(fig,'loading')

    fig,(a,b) = plt.subplots(1,2,figsize=(6.25,2.2))
    with np.load(out/'decay.npz') as traces:
        t = traces['t']
        for label in ('B','C'):
            a.plot(t,traces[label+'500']*1000,label='Model '+label,lw=1.3)
    a.axvline(4,color='0.4',ls=':',label='Gust ends')
    a.set(xlim=(0,15),xlabel='Time (s)',ylabel='Tip offset (mm)',title='Same structural damping')
    a.set_ylim(top=1.75*a.get_ylim()[1])  # headroom so the legend clears the oscillations
    a.legend(loc='upper right', ncol=3, columnspacing=1)
    b.plot(series('decay','damping')[1:],series('decay','settling')[1:],'o-',color=colors[1])
    b.set(xlabel='Structural damping (N s/m²)',ylabel='Settling time (s)',title='After gust cutoff, model C')
    save(fig,'damping')

    fig,(a,b) = plt.subplots(1,2,figsize=(6.25,2.4))
    for i,row in enumerate(data['peaks']):
        rows = [r for r in data['frequencies'] if (r['model'],r['beta'])==(row['model'],row['beta'])]
        for axis, name in [(a,'Model '+row['model']), (b,'β = '+str(row['beta']))]:
            if (axis is a and i>1) or (axis is b and i==0):
                continue
            axis.plot([r['f'] for r in rows],[1000*r['amplitude'] for r in rows],
                      color=colors[i],label=name)
            axis.plot(row['f'],1000*row['amplitude'],'o',color=colors[i],ms=4)
    a.axvline(data['peaks'][0]['natural'],ls=':',color='0.4',label='Natural frequency')
    a.set(title='Aerodynamic damping',xlim=(.2,1.4))
    b.set(title='Stiffness taper, model C',xlim=(.65,1.3))
    b.set_ylim(top=122)  # headroom so the legend clears the curves
    for axis in (a,b):
        axis.set(xlabel='Gust frequency (Hz)',ylabel='Periodic tip amplitude (mm)')
    a.legend(loc='upper left')
    b.legend(loc='upper center', ncol=2)
    save(fig,'frequency')

    def cell(value, spec):
        if value is None:
            return '--'
        if spec == 'sci':
            mantissa, exponent = format(value, '.2e').split('e')
            return rf'${mantissa}\times10^{{{int(exponent)}}}$'
        return format(value, spec)

    def table(name, keys, formats):
        lines = [' & '.join(cell(r[k], spec)
                            for k,spec in zip(keys.split(),formats.split()))+r' \\' for r in data[name]]
        (out/(name+'_rows.tex')).write_text('\n'.join(lines)+'\n')
    table('convergence','n static_max tapered_max space space_order steps time time_order',
          'd sci sci sci .3f d sci .3f')
    table('peaks','model beta natural f amplitude largest fixed','s .2f .4f .3f .5f .5f .5f')
    table('decay','model damping excursion settling','s d .5f .3f')
    table('refinement','model beta study amplitude f peak settling','s .2f s .5f .3f .5f .3f')
    vals = dict(Reduction=100*(1-data['peaks'][1]['amplitude']/data['peaks'][0]['amplitude']),
                Ratio=data['loads'][0]['peak']/data['loads'][0]['static'])
    (out/'values.tex').write_text(''.join('\\newcommand{\\%s}{%.2f}\n'%(k,v) for k,v in vals.items()))


if __name__ == '__main__':
    import json
    path = Path(__file__).resolve().parent/'results'
    export(path,json.loads((path/'metrics.json').read_text()))
