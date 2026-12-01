import unittest
import numpy as np
from compare_samplers import BudgetReached, Objective, potential, validate


class SamplerChecks(unittest.TestCase):
    def test_reference_and_gradient(self):
        self.assertEqual(validate()['gradient_checks'], 'passed')

    def test_permutation_invariance(self):
        from compare_samplers import ROOT
        points = np.loadtxt(ROOT / 'data' / '38.txt')
        permutation = np.random.default_rng(5).permutation(38)
        self.assertAlmostEqual(potential(points.reshape(-1)), potential(points[permutation].reshape(-1)), places=10)

    def test_budget_and_confinement(self):
        from compare_samplers import ROOT
        points = np.loadtxt(ROOT / 'data' / '38.txt')
        objective = Objective(1)
        self.assertLess(objective(points.reshape(-1)), -173)
        with self.assertRaises(BudgetReached):
            objective(points.reshape(-1))
        points[0, 0] = 20
        self.assertGreater(Objective(2)(points.reshape(-1)), 1e80)


if __name__ == '__main__':
    unittest.main()
