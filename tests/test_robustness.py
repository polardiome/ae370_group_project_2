"""Regression checks for solver inputs, experiments and result publication."""
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from integrators import march
from studies import AIR, BASE, gust_run, model, step_load, sweep
from verification import harmonic_tip, manufactured, temporal
import wing_project


class InputTests(unittest.TestCase):
    def test_multiple_load_channels(self):
        # With A = 0 the exact integral of a linear load is quadratic.
        y = march([[0, 0], [0, 0]], [[1, 2], [-1, 1]], [0, 1], .5,
                  [[0, 1], [1, 1], [2, 1]])
        np.testing.assert_allclose(y, [[0, 1], [1.25, 1.25], [3, 1]])

    def test_invalid_integrator_inputs(self):
        args = dict(A=np.eye(2), r=[1, 1], initial=[0, 0], dt=.1, load=[0, 1])
        for invalid in (dict(A=np.eye(1)), dict(A=np.zeros((2, 1))), dict(r=[1]),
                        dict(initial=[[0], [0]]), dict(initial=[0, np.inf]),
                        dict(load=[[0, 1], [1, 0]]), dict(load=[1]), dict(load=[1, np.nan]),
                        dict(load=[1, 1j]), dict(dt=np.nan)):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                march(**(args | invalid))

    def test_invalid_physical_parameters(self):
        for invalid in (dict(beta=1), dict(mass=np.nan), dict(length=0),
                        dict(rigidity=np.inf), dict(damping=-1)):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                replace(BASE, **invalid)
        with self.assertRaises(ValueError):
            replace(AIR, speed=0)
        with self.assertRaises(ValueError):
            model('C', damping=-1)
        for n in (2, 4.5):
            with self.assertRaises(ValueError):
                BASE.modes(n)
        with self.assertRaises(ValueError):
            BASE.simulate(4, .1, [0, 1], start=[1])
        with self.assertRaises(ValueError):
            BASE.equilibrium(4, np.inf)

    def test_invalid_experiments(self):
        for study in (manufactured, temporal):
            with self.assertRaises(ValueError):
                study(8, 0)
        for invalid in (dict(label='A'), dict(f=0), dict(f=np.inf), dict(dt=-1),
                        dict(extra=-1), dict(angle=np.nan), dict(label='B', damping=0)):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                gust_run(**(dict(label='C', f=1.) | invalid))
        with self.assertRaises(ValueError):
            step_load(1, dt=0)
        with self.assertRaises(ValueError):
            sweep('C', 0., spacing=0.)
        with self.assertRaisesRegex(ValueError, 'boundary'):
            sweep('C', 0., n=12, dt=.01, center=.5, spacing=.008)


class ExperimentTests(unittest.TestCase):
    def test_steady_lift_without_a_gust_stays_at_equilibrium(self):
        history = {}
        with patch('studies.AIR', replace(AIR, gust=0.)):
            periodic = gust_run('C', 1., n=12, dt=.02, archive=history)
            burst = gust_run('C', 1., n=12, dt=.02, burst=True)
        self.assertEqual(periodic['amplitude'], 0.)
        self.assertEqual(periodic['cycle_change'], 0.)
        self.assertEqual(burst['excursion'], 0.)
        self.assertEqual(burst['settling'], 0.)
        np.testing.assert_array_equal(history['state'][:, :12] - history['equilibrium'], 0.)
        np.testing.assert_array_equal(history['state'][:, 12:], 0.)

    def test_periodic_amplitude_against_frequency_domain(self):
        # Independent of time marching and the cycle measurement algorithm.
        n = 24
        for label, beta, f in [('B', 0., 1.01), ('C', .75, .912)]:
            with self.subTest(model=label):
                beam = model(label, beta)
                exact = harmonic_tip(beam, n, f, AIR.feedback*AIR.gust)
                result = gust_run(label, f, beta, n=n)
                self.assertAlmostEqual(result['amplitude']/exact, 1., delta=.001)

    def test_burst_settles_after_last_crossing(self):
        history = {}
        result = gust_run('C', 1.3, n=12, dt=.01, burst=True, archive=history)
        cutoff = np.searchsorted(history['t'], 4/1.3 - 1e-12)
        self.assertAlmostEqual(history['t'][cutoff], 4/1.3)
        np.testing.assert_array_equal(history['gust'][cutoff:], 0.)
        offset = abs(history['state'][:, 11] - history['equilibrium'][-1])
        first = cutoff + round(result['settling']/result['dt'])
        self.assertGreater(offset[first-1], .02*offset.max())
        self.assertLessEqual(offset[first:].max(), .02*offset.max())

    def test_coarse_step_does_not_erase_gust(self):
        result = gust_run('C', 1., n=8, dt=1.)
        self.assertLessEqual(result['dt'], .25)
        self.assertGreater(result['amplitude'], 0)
        self.assertTrue(np.isfinite(result['cycle_change']))

    def test_step_ends_at_ten_seconds(self):
        result = step_load(1000, n=8, dt=.8)
        y = BASE.simulate(8, 10/13, np.full(14, 1000))
        self.assertAlmostEqual(result['peak'], np.max(abs(y[:, 7])))


class PublicationTests(unittest.TestCase):
    def test_validation_rejects_converged_but_inaccurate_response(self):
        row = gust_run('C', 1.)
        data = dict(convergence=[dict(space_order=2., time_order=2.)],
                    frequencies=[row], angles=[], decay=[], stability=[], refinement=[])
        wing_project.validate(data)
        row['amplitude'] *= 1.02
        with self.assertRaisesRegex(ValueError, 'harmonic'):
            wing_project.validate(data)

    def test_failed_generation_preserves_outputs(self):
        def fail(out):
            (out/'baseline.npz').write_bytes(b'incomplete')
            raise ValueError('failed validation')

        with TemporaryDirectory() as temp:
            path = Path(temp)/'baseline.npz'
            path.write_bytes(b'previous')
            with patch.object(wing_project, 'calculate', side_effect=fail):
                with self.assertRaisesRegex(ValueError, 'failed validation'):
                    wing_project.main(temp)
            self.assertEqual(path.read_bytes(), b'previous')
            self.assertEqual(list(Path(temp).iterdir()), [path])

    def test_validation_matches_baselines_by_model_and_taper(self):
        base = dict(study='base', model='C', beta=0., f=1., amplitude=.08,
                    peak=.4, settling=5., step_peak=.6)
        fine = dict(base, study='fine grid')
        other = dict(base, beta=.75, f=.912)
        data = dict(convergence=[dict(space_order=2., time_order=2.)],
                    frequencies=[], angles=[], decay=[], stability=[],
                    refinement=[fine, other, base])
        wing_project.validate(data)
        fine['amplitude'] *= 1.02
        with self.assertRaisesRegex(ValueError, 'amplitude'):
            wing_project.validate(data)
        fine['settling'] = None
        with self.assertRaisesRegex(ValueError, 'Settling'):
            wing_project.validate(data)
