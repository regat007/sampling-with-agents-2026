import unittest
import numpy as np
from benchmark import generator, solve, simulate


class KineticsTests(unittest.TestCase):
    def test_generator(self):
        matrix = generator()
        np.testing.assert_allclose(matrix.sum(axis=1), 0, atol=1e-14)
        off_diagonal = matrix.copy()
        np.fill_diagonal(off_diagonal, 0)
        self.assertTrue(np.all(off_diagonal >= 0))

    def test_known_answers(self):
        committor, mfpt = solve(generator())
        np.testing.assert_allclose(committor, [0, 1/6, 20/21, 1])
        self.assertAlmostEqual(mfpt[0], 79/11)
        np.testing.assert_allclose(generator()[:3, :3] @ mfpt[:3], -np.ones(3))

    def test_rate_scaling(self):
        committor, mfpt = solve(generator())
        faster_committor, faster_mfpt = solve(2*generator())
        np.testing.assert_allclose(faster_committor, committor)
        np.testing.assert_allclose(faster_mfpt, mfpt/2)

    def test_reproducible_sampling(self):
        np.testing.assert_array_equal(simulate(generator(), runs=10), simulate(generator(), runs=10))


if __name__ == '__main__':
    unittest.main()
