"""Check the lemmas, the worked examples and all 400 adaptive updates."""

import unittest

import numpy as np
from numpy.linalg import norm
from threadpoolctl import threadpool_limits

from benchmark import audit_run, data, first, load_runs, pairs, tail, choose


class TestAdaptive(unittest.TestCase):
    def test_signed_spectrum_and_optimal_rank(self):
        matrix = np.diag([4.0, -3.0, 0.1])
        w, Q = pairs(matrix)
        np.testing.assert_allclose(abs(w), np.linalg.svd(matrix, compute_uv=False))
        cutoff = 0.02 * norm(matrix)
        k = first(tail(w), cutoff)
        self.assertEqual(k, 2)
        approx = (Q[:, :k] * w[:k]) @ Q[:, :k].T
        np.testing.assert_allclose(approx, np.diag([4.0, -3.0, 0.0]))
        self.assertLessEqual(norm(matrix - approx), cutoff)
        self.assertGreater(tail(w)[k - 1], cutoff)

    def test_local_loss_accumulates(self):
        A = np.diag([100.0, 1.9, 1.9])
        local = audit_run(A, 1, "local", 0.02, 100)[0]
        cumulative = audit_run(A, 1, "budget", 0.02, 100)[0]
        self.assertEqual(local[1], 1)
        self.assertGreater(local[2], 0.02)
        self.assertEqual(cumulative[1], 2)
        self.assertLessEqual(cumulative[2], 0.02)

    def test_residual_counts_twice(self):
        w = np.array([4.0, 0.1])
        _, bound = choose(w, "budget", 0.1, 25.0, 0.3, 0.2, 1, 1, 0)
        self.assertAlmostEqual(bound, np.sqrt(0.3**2 + 2 * 0.2**2))
        with self.assertRaises(ArithmeticError):
            choose(w, "budget", 0.01, 25.0, 0.0, 0.2, 1, 1, 0)

    def test_recorded_streams(self):
        steps = 0
        with threadpool_limits(limits=1):
            for case in load_runs():
                if case["n"] != 200:
                    continue
                A = data(case["kind"], case["seed"])
                for rule in ("fixed", "budget"):
                    h = audit_run(A, 20, rule, 0.02, 100)
                    old = np.asarray(case["runs"][rule]["hist"])
                    np.testing.assert_array_equal(h[:, 1], old[:, 1])
                    np.testing.assert_allclose(h[:, 2], old[:, 2], atol=1e-8)
                    if rule == "budget":
                        self.assertTrue(np.all(h[:, 2] <= h[:, 7] + 1e-8))
                        self.assertTrue(np.all(h[:, 7] <= 0.02 + 1e-10))
                        steps += len(h)
        self.assertEqual(steps, 400)


if __name__ == "__main__":
    unittest.main()
