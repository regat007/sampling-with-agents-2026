import json
from pathlib import Path
import numpy as np


def generator():
    rates = np.array([[0, 1, 0.1, 0], [1, 0, 0, 0.2], [0.1, 0, 0, 2], [0, 0.2, 2, 0]], dtype=float)
    rates[np.diag_indices(4)] = -rates.sum(axis=1)
    return rates


def solve(generator_matrix):
    interior = [1, 2]
    committor = np.array([0, 0, 0, 1], dtype=float)
    committor[interior] = np.linalg.solve(generator_matrix[np.ix_(interior, interior)], -generator_matrix[interior, 3])
    nonabsorbing = [0, 1, 2]
    mfpt = np.zeros(4)
    mfpt[nonabsorbing] = np.linalg.solve(-generator_matrix[np.ix_(nonabsorbing, nonabsorbing)], np.ones(3))
    return committor, mfpt


def simulate(generator_matrix, seed=2026, runs=1000):
    random = np.random.default_rng(seed)
    times = []
    for repetition in range(runs):
        state = 0
        elapsed = 0.0
        while state != 3:
            escape_rate = -generator_matrix[state, state]
            elapsed += random.exponential(1 / escape_rate)
            probabilities = generator_matrix[state].copy()
            probabilities[state] = 0
            state = random.choice(4, p=probabilities / escape_rate)
        times.append(elapsed)
    return np.asarray(times)


if __name__ == '__main__':
    matrix = generator()
    committor, mfpt = solve(matrix)
    samples = simulate(matrix)
    result = {'convention': 'Row-source continuous-time generator; rates in inverse arbitrary time units.',
              'committor_A0_B3': committor.tolist(), 'mfpt_to_3': mfpt.tolist(),
              'simulation_seed': 2026, 'runs': len(samples), 'estimated_mfpt_from_0': float(samples.mean()),
              'standard_error': float(samples.std(ddof=1) / np.sqrt(len(samples)))}
    output = Path(__file__).parent / 'outputs' / 'baseline_result.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(result, indent=2), encoding='utf-8')
    print(json.dumps(result, indent=2))
