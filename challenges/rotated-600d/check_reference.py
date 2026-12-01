import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from benchmark import Benchmark, DIMENSION


def main():
    benchmark = Benchmark()
    parameter_path = Path(__file__).with_name('benchmark.params')
    with parameter_path.open(encoding='utf-8') as handle:
        assert int(handle.readline()) == DIMENSION
        parameters = np.loadtxt(handle)
    expected = np.vstack((benchmark.reflections, np.column_stack(
        [benchmark.coupling_a, benchmark.coupling_b, benchmark.stiffness])))
    np.testing.assert_allclose(parameters, expected, rtol=0, atol=1e-14)
    rng = np.random.default_rng(20261201)
    coordinates = rng.normal(0, 0.1, DIMENSION)
    np.testing.assert_allclose(benchmark.to_observed(benchmark.to_latent(coordinates)),
                               coordinates, rtol=0, atol=1e-13)
    _, gradient = benchmark.evaluate(coordinates)
    for _ in range(3):
        direction = rng.normal(size=DIMENSION)
        direction /= np.linalg.norm(direction)
        step = 1e-5
        difference = (benchmark.evaluate(coordinates + step * direction)[0]
                      - benchmark.evaluate(coordinates - step * direction)[0]) / (2 * step)
        np.testing.assert_allclose(difference, gradient @ direction, rtol=0, atol=1e-7)
    known = {'minimum_A': (0, 0), 'minimum_B': (0, 0),
             'saddle_lower': (1.941527934964, 1), 'saddle_upper': (3.512741596286, 1),
             'index2_center': (10, 2)}
    checks = {}
    for label, point in benchmark.stationary_points().items():
        energy, gradient, hessian = benchmark.evaluate(point, hessian=True)
        index = int(np.count_nonzero(eigh(hessian, eigvals_only=True) < -1e-7))
        assert np.linalg.norm(gradient) < 1e-10
        expected_energy, expected_index = known[label]
        np.testing.assert_allclose(energy, expected_energy, rtol=0, atol=1e-9)
        assert index == expected_index
        checks[label] = {'energy_kcal_mol': energy, 'hessian_index': index}
    print(json.dumps({'status': 'passed', 'stationary_points': checks, 'path_search': 'not_run'}, indent=2))


if __name__ == '__main__':
    main()
