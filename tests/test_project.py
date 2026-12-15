"""Run from repository root with python -m unittest discover -s tests -v."""
import unittest
import numpy as np
from integrators import march
from wing_model import Beam, static_profile, tapered_profile
from verification import manufactured, temporal
from studies import AIR, BASE, model, gust_run, step_load


class MethodTests(unittest.TestCase):
    def test_scalar_amplification(self):
        y = march(np.array([[-3.]]), np.ones(1), [1.], .1, np.zeros(2))
        self.assertAlmostEqual(y[-1, 0], .85/1.15)

    def test_time_dependent_load(self):
        t = np.linspace(0, 1, 11)
        y = march(np.zeros((1,1)), np.ones(1), [0.], .1, 2*t)
        np.testing.assert_allclose(y[:, 0], t**2)
        with self.assertRaises(ValueError):
            march(np.eye(1), np.ones(1), [0.], 0, t)

    def test_independent_dynamic_solution(self):
        coarse, fine = (manufactured(n, 2048)[0] for n in [32,64])
        self.assertLess(fine, 6e-5)
        self.assertAlmostEqual(coarse/fine, 4, delta=.1)

    def test_temporal_order(self):
        self.assertAlmostEqual(temporal(32,64)[0]/temporal(32,128)[0],4,delta=.02)


class PhysicsTests(unittest.TestCase):
    def test_static_profiles(self):
        for beta in (0., .5):
            b = Beam(1,1,1,0,beta)
            x = b.grid(64)
            exact = tapered_profile(x) if beta else static_profile(x,1,1,1)
            np.testing.assert_allclose(b.equilibrium(64,1),exact,atol=3.1e-5)

    def test_stiffness_and_tip(self):
        n = 16
        b = Beam(1,1,1,0,.5)
        K = b.stiffness(n)
        np.testing.assert_allclose(K[-1,-3:],2*n**4*(1-.5*(n-1)/n)*np.array([1,-2,1]))
        K[-1] /= 2
        np.testing.assert_allclose(K,K.T)
        self.assertGreater(np.linalg.eigvalsh(K).min(),0)

    def test_free_vibration(self):
        n = 40
        b = model('A', damping=0)
        omega, modes = b.modes(n)
        exact = 1.875104**2*np.sqrt(b.rigidity/b.mass)/b.length**2
        self.assertLess(abs(omega[0]/exact-1),.001)
        y = b.simulate(n, .002, np.zeros(1501), modes[:,0])
        energy = (y[:,n:]**2+omega[0]**2*y[:,:n]**2)
        energy[:,-1] /= 2
        np.testing.assert_allclose(energy.sum(axis=1),energy[0].sum(),rtol=1e-7)

    def test_feedback_and_load(self):
        self.assertEqual(model('C').damping-AIR.feedback, BASE.damping)
        self.assertEqual(model('B'),BASE)
        self.assertAlmostEqual(step_load(5000)['peak'],2*step_load(2500)['peak'])

    def test_angle_offsets(self):
        a,b = [gust_run('C',1.,angle=i,n=16,dt=.01) for i in (0,2)]
        self.assertAlmostEqual(a['amplitude'],b['amplitude'],places=8)
        self.assertAlmostEqual(b['mean'],b['equilibrium'],places=8)
