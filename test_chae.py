"""Small independent checks on the Chae solver and sampling convention."""
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from solve_chae import projector, solve


class ChaeTests(unittest.TestCase):
    def test_integer_dithers(self):
        # Each detector position sees every scene value exactly once.
        n = 11
        p = np.tile(np.arange(n), n)
        k = np.repeat(np.arange(n), n)
        scene_index = (p+k) % n
        a = csr_matrix((np.ones(n*n, 'f'), (np.arange(n*n), scene_index)),
                       shape=(n*n, n))
        gain = np.linspace(-.2,.2,n)
        level = np.linspace(.035,-.035,n)
        scene = 5 + .11*np.sin(np.arange(n))
        y = (gain[p]+level[k]+scene[scene_index]).astype('f')
        fit = solve(y,p,k,a,n,n,10)
        for actual, expected in [(fit.gain,gain),(fit.level,level),(fit.scene,scene)]:
            np.testing.assert_allclose(actual,expected,rtol=0,atol=2.e-6)

    def test_misaligned_sample(self):
        n = 21
        p = np.tile(np.arange(n),n)
        k = np.repeat(np.arange(n),n)
        idx = (p+k)%n
        a = csr_matrix((np.ones(n*n,'f'), (np.arange(n*n), idx)), shape=(n*n,n))
        truth = np.linspace(-.15,.15,n)
        y = (truth[p] + np.cos(idx) + .015*np.sin(k)).astype('f')
        y[0] += 1.
        plain = solve(y,p,k,a,n,n,90)
        robust = solve(y,p,k,a,n,n,90,reliability=np.ones_like(y))
        self.assertLess(np.std(robust.gain-truth), .1*np.std(plain.gain-truth))
        self.assertGreater(robust.information[0], n-2)
        self.assertLess(robust.information[0], n-.5)

    def test_bilinear_linear_scene(self):
        x = np.array([0., .25, 2.8])
        y = np.array([1.5, 0., 1.7])
        r,c = np.indices((3,4))
        a = projector(x,y,4,12)
        np.testing.assert_allclose(a @ (7+2*c-3*r).ravel(),7+2*x-3*y)
        with self.assertRaises(ValueError):
            projector(x-1,y,4,12)
