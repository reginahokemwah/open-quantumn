"""Independent small-system benchmarks and numerical regression tests."""
import unittest
from math import comb
from functools import reduce

import numpy as np
from scipy.linalg import expm
from threadpoolctl import threadpool_limits

from src.model import (CentralCut, make_chain, evolve, observables,
                       split_evolve, two_spin_exact)
from src.experiment import convergence


def full_space_four_spin(rate, tau):
    """Independent dense 16-state construction using Pauli matrices."""
    eye = np.eye(2)
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])

    def at(site, op):
        return reduce(np.kron, [op if site == k else eye for k in range(4)])

    h = sum(at(i, p) @ at(i+1, p) / 2 for i in range(3) for p in (x, y))
    identity = np.eye(16)
    # Independent column-major vectorization with explicit collapse terms.
    liouv = -1j * (np.kron(identity, h) - np.kron(h.T, identity))
    for i in range(4):
        zi = at(i, z)
        liouv += rate / 2 * (np.kron(zi, zi) - np.eye(256))
    initial = np.zeros((16, 16))
    initial[10, 10] = 1.0  # |1010>
    rho = expm(tau * liouv) @ initial.ravel(order="F")
    return rho.reshape((16, 16), order="F")


class TestPhysics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.limit = threadpool_limits(limits=1, user_api="blas")

    @classmethod
    def tearDownClass(cls):
        cls.limit.restore_original_limits()

    def test_sector_and_boundaries(self):
        for n in (2, 4, 6, 8):
            c = make_chain(n)
            self.assertEqual(len(c.H), comb(n, n//2))
            np.testing.assert_array_equal(c.H, c.H.T)
            np.testing.assert_array_equal(c.bits.sum(axis=1), n//2)
            np.testing.assert_array_equal(c.bits[np.argmax(c.rho0.diagonal())], [1, 0]*(n//2))
            self.assertEqual(c.H[:, np.argmax(c.rho0.diagonal())].sum(), n - 1)

    def test_full_space_generator(self):
        c = make_chain(4)
        for rate in (0., .35, 2.):
            direct = full_space_four_spin(rate, .87)
            reduced = evolve(c, rate, [0, .87])[-1]
            embedded = np.zeros_like(direct)
            embedded[np.ix_(c.labels, c.labels)] = reduced
            np.testing.assert_allclose(embedded, direct, atol=2e-13, rtol=0)

    def test_partial_transpose_matches_full_space(self):
        rng = np.random.default_rng(420)
        for n in (2, 4, 6, 8):
            c = make_chain(n)
            d = len(c.H)
            mat = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
            rho = mat @ mat.conj().T
            rho /= np.trace(rho)
            full = np.zeros((2**n, 2**n), complex)
            full[np.ix_(c.labels, c.labels)] = rho
            w = 2**(n//2)
            pt = full.reshape(w,w,w,w).transpose(2,1,0,3).reshape(full.shape)
            expected = np.log2(np.linalg.svd(pt, compute_uv=False).sum())
            self.assertAlmostEqual(CentralCut(c).log_negativity(rho[None])[0], expected, places=12)

    def test_separable_and_bell_states(self):
        c = make_chain(2)
        states = np.stack([c.rho0, np.eye(2)/2, np.ones((2,2))/2])
        np.testing.assert_allclose(CentralCut(c).log_negativity(states), [0,0,1], atol=1e-14)

    def test_exact_under_critical_and_overdamping(self):
        t = np.linspace(0, 5, 101)
        c = make_chain(2)
        for rate in (0., .05, .2, 1.999999, 2., 2.000001, 4.):
            y = CentralCut(c).log_negativity(evolve(c, rate, t))
            np.testing.assert_allclose(y, two_spin_exact(rate, t), atol=1e-11, rtol=0)

    def test_closed_chain_diagonalization(self):
        c = make_chain(6)
        t = np.linspace(0, 5, 27)
        a, b = evolve(c, 0, t), split_evolve(c, 0, t)
        np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)

    def test_density_matrix_properties(self):
        c = make_chain(6)
        obs = observables(c, evolve(c, .4, np.linspace(0, 8, 81)))
        for key in ("trace_error", "number_error", "hermiticity_error"):
            self.assertLess(obs[key].max(), 1e-11)
        self.assertGreater(obs["minimum_eigenvalue"].min(), -1e-11)
        self.assertLessEqual(np.diff(obs["purity"]).max(), 1e-11)
        self.assertAlmostEqual(obs["imbalance"][0], 1.0)
        self.assertLess(obs["purity"][-1], .1)
        self.assertGreater(obs["log_negativity"].max(), .8)

    def test_time_refinement(self):
        rows = convergence()
        for row in rows[1:]:
            self.assertAlmostEqual(row["order"], 2, delta=.01)
        self.assertLess(rows[-1]["max_log_negativity_error"], 3e-6)

    def test_invalid_inputs(self):
        for size in (0, 3, 10):
            with self.assertRaises(ValueError):
                make_chain(size)
        c = make_chain(4)
        for grid in ([1,2], [0], [0,1,.9], [0, .1, .3], [0, np.nan]):
            with self.assertRaises(ValueError):
                evolve(c, .1, grid)
        for rate in (-1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                evolve(c, rate, [0, .1])


if __name__ == "__main__":
    unittest.main()
