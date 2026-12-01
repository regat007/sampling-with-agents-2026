import json
from pathlib import Path
import shutil

import numpy as np
from scipy.linalg import eigh
from scipy.integrate import solve_ivp


DIMENSION = 600
STABLE_DIMENSION = 598
WORK = Path(__file__).resolve().parent


class Benchmark:
    def __init__(self):
        grid = np.arange(DIMENSION, dtype=float) + 0.5
        desired_first = np.sqrt(2.0 / DIMENSION) * np.cos(np.pi * grid / DIMENSION)
        desired_second = np.sqrt(2.0 / DIMENSION) * np.cos(2.0 * np.pi * grid / DIMENSION)
        first = np.eye(1, DIMENSION, 0).ravel() - desired_first
        first /= np.linalg.norm(first)
        rotated_second = desired_second - 2.0 * first.dot(desired_second) * first
        second = np.eye(1, DIMENSION, 1).ravel() - rotated_second
        second /= np.linalg.norm(second)
        third = np.sin(grid * np.sqrt(2.0))
        third[:2] = 0.0
        third /= np.linalg.norm(third)
        self.reflections = np.column_stack([first, second, third])
        stable_grid = np.arange(STABLE_DIMENSION, dtype=float) + 1.0
        self.coupling_a = 0.6 * np.sin(2.0 * np.pi * stable_grid / STABLE_DIMENSION) / np.sqrt(STABLE_DIMENSION)
        self.coupling_b = 0.4 * np.cos(2.0 * np.pi * stable_grid / STABLE_DIMENSION) / np.sqrt(STABLE_DIMENSION)
        self.stiffness = 2.0 + 4.0 * (stable_grid - 1.0) / (STABLE_DIMENSION - 1.0)
        self.rotation = np.column_stack([self.to_latent(column) for column in np.eye(DIMENSION)])

    def to_latent(self, coordinates):
        latent = np.array(coordinates, dtype=float, copy=True)
        for reflection in self.reflections.T:
            latent -= 2.0 * reflection.dot(latent) * reflection
        return latent

    def to_observed(self, latent):
        coordinates = np.array(latent, dtype=float, copy=True)
        for reflection in self.reflections.T[::-1]:
            coordinates -= 2.0 * reflection.dot(coordinates) * reflection
        return coordinates

    def on_valley(self, reaction_u, reaction_v):
        center = self.coupling_a * reaction_u * reaction_v + self.coupling_b * (reaction_u**2 - 1.0)
        return self.to_observed(np.r_[reaction_u, reaction_v, center])

    def evaluate(self, coordinates, hessian=False):
        latent = self.to_latent(coordinates)
        reaction_u, reaction_v = latent[:2]
        radius_error = reaction_u**2 + reaction_v**2 - 1.0
        residual = latent[2:] - self.coupling_a * reaction_u * reaction_v - self.coupling_b * (reaction_u**2 - 1.0)
        weighted = self.stiffness * residual
        derivative_u = self.coupling_a * reaction_v + 2.0 * self.coupling_b * reaction_u
        derivative_v = self.coupling_a * reaction_u
        energy = 10.0 * (radius_error**2 + 0.3 * reaction_v**2 + 0.1 * reaction_v**3) + 0.5 * weighted.dot(residual)
        gradient_latent = np.r_[40.0 * reaction_u * radius_error - weighted.dot(derivative_u),
                                10.0 * (4.0 * reaction_v * radius_error + 0.6 * reaction_v + 0.3 * reaction_v**2)
                                - weighted.dot(derivative_v), weighted]
        gradient = self.to_observed(gradient_latent)
        if not hessian:
            return float(energy), gradient
        matrix = np.zeros((DIMENSION, DIMENSION))
        matrix[0, 0] = 10.0 * (12.0 * reaction_u**2 + 4.0 * reaction_v**2 - 4.0) + (self.stiffness * derivative_u**2).sum() - 2.0 * weighted.dot(self.coupling_b)
        matrix[1, 1] = 10.0 * (4.0 * reaction_u**2 + 12.0 * reaction_v**2 - 3.4 + 0.6 * reaction_v) + (self.stiffness * derivative_v**2).sum()
        matrix[0, 1] = matrix[1, 0] = 80.0 * reaction_u * reaction_v + (self.stiffness * derivative_u * derivative_v).sum() - weighted.dot(self.coupling_a)
        matrix[0, 2:] = matrix[2:, 0] = -self.stiffness * derivative_u
        matrix[1, 2:] = matrix[2:, 1] = -self.stiffness * derivative_v
        matrix[np.arange(2, DIMENSION), np.arange(2, DIMENSION)] = self.stiffness
        return float(energy), gradient, self.rotation.T @ matrix @ self.rotation

    def stationary_points(self):
        roots = np.roots([4.0, 0.3, -3.4])
        return {'minimum_A': self.on_valley(-1.0, 0.0), 'minimum_B': self.on_valley(1.0, 0.0),
                'saddle_upper': self.on_valley(0.0, max(roots)),
                'saddle_lower': self.on_valley(0.0, min(roots)), 'index2_center': self.on_valley(0.0, 0.0)}


def write_xyz(filename, frames, benchmark):
    with filename.open('w') as output:
        for frame in frames:
            energy = benchmark.evaluate(frame)[0]
            output.write('200\nEnergy_kcal_mol= %.16E; general coordinates, not atoms\n' % energy)
            for triple in frame.reshape(-1, 3):
                output.write('AX ' + ' '.join('%.16E' % value for value in triple) + '\n')


def prepare():
    benchmark = Benchmark()
    with (WORK / 'benchmark.params').open('w') as output:
        output.write('600\n')
        np.savetxt(output, benchmark.reflections, fmt='%.17e')
        np.savetxt(output, np.column_stack([benchmark.coupling_a, benchmark.coupling_b, benchmark.stiffness]), fmt='%.17e')
    stationary = benchmark.stationary_points()
    endpoints = WORK / 'endpoints'
    endpoints.mkdir(exist_ok=True)
    for name, coordinates in stationary.items():
        np.savetxt(endpoints / (name + '.txt'), coordinates.reshape(-1, 3), fmt='%.17e')
    requests = {name: coordinates.tolist() for name, coordinates in stationary.items()}
    generator = np.random.default_rng(20261120)
    for sample in range(2):
        latent = generator.normal(0.0, 0.07, DIMENSION)
        latent[:2] = [0.37 - 0.8 * sample, -0.43 + sample]
        requests['off_valley_%d' % sample] = benchmark.to_observed(latent).tolist()
    probe = WORK / 'probe'
    probe.mkdir(exist_ok=True)
    (probe / 'probe_requests.json').write_text(json.dumps(requests) + '\n')
    with (probe / 'probe_requests.txt').open('w') as output:
        output.write(str(len(requests)) + '\n')
        for name, coordinates in requests.items():
            output.write(name + '\n')
            np.savetxt(output, coordinates, fmt='%.17e')
    shutil.copy2(WORK / 'benchmark.params', probe / 'benchmark.params')
    plugin = probe / 'plugin.so'
    if not plugin.exists():
        plugin.symlink_to('../build/benchmark.so')
    for direction, sign in [('upper', 1.0), ('lower', -1.0)]:
        directory = WORK / 'inputs' / direction
        directory.mkdir(parents=True, exist_ok=True)
        coordinates = stationary['minimum_A']
        options = ['NOPOINTS', 'NOTRANSROT', 'NONEBMIND', 'NOINVERSION', 'NOFRQS', 'ZEROS 0', 'RANSEED 20261120',
                   'UPDATES 10', 'NEWCONNECT 6 2 8.0 100.0 32 2 1.0D-6',
                   'NEBREADGUESS seed.xyz', 'NEWNEB 16 3000 1.0D-6', 'NEBK 5.0',
                   'ADJUSTK 5 5.0 1.03', 'USEDIAG 2', 'DIJKSTRA EXP', 'DUMPBESTPATH',
                   'DUMPALLPATHS', 'REOPTIMISEENDPOINTS', 'EDIFFTOL 1.0D-7',
                   'GEOMDIFFTOL 1.0D-4', 'MAXERISE 1.0D-6 1.0',
                   'BFGSTS 300 20 100 1.0D-8 100', 'BFGSTSPC 1.0D-7',
                   'BFGSMIN 1.0D-8', 'NOHESS', 'MAXSTEP 0.05', 'TRAD 0.1', 'MAXMAX 0.2',
                   'BFGSCONV 1.0D-8', 'PUSHOPT 0.05 0.0001 100', 'STEPS 300',
                   'BFGSSTEPS 5000', 'MAXBFGS 0.05', 'PATH 500 1.0D-8', 'USERPOT']
        text = '\n'.join(options) + '\n'
        text += ''.join('AX ' + ' '.join('%.17E' % value for value in triple) + '\n' for triple in coordinates.reshape(-1, 3))
        (directory / 'odata').write_text(text)
        np.savetxt(directory / 'finish', stationary['minimum_B'].reshape(-1, 3), fmt='%.17e')
        frames = [benchmark.on_valley(-np.cos(angle), sign * np.sin(angle)) for angle in np.linspace(0.0, np.pi, 18)]
        write_xyz(directory / 'seed.xyz', frames, benchmark)
    return benchmark


def validate():
    benchmark = Benchmark()
    requests = json.loads((WORK / 'probe/probe_requests.json').read_text())
    compiled = json.loads((WORK / 'probe/probe_results.json').read_text())
    report = {'observed_dimension': DIMENSION, 'reactive_intrinsic_dimension': 2,
              'stable_modes': STABLE_DIMENSION, 'full_potential_hessian_rank_at_minima': 600,
              'energy_unit': 'kcal/mol', 'coordinate_unit': 'dimensionless',
              'rotation_orthogonality_max_error': float(np.max(np.abs(benchmark.rotation @ benchmark.rotation.T - np.eye(DIMENSION)))),
              'stationary_points': {}, 'compiled_plugin_checks': {}, 'downhill_connectivity': {}}
    for name, values in requests.items():
        coordinates = np.asarray(values)
        energy, gradient, hessian = benchmark.evaluate(coordinates, True)
        record = compiled[name]
        compiled_hessian = np.fromfile(WORK / 'probe' / record['hessian_file'], dtype=np.float64).reshape((DIMENSION, DIMENSION), order='F')
        differences = {'energy_abs_error_kcal_mol': abs(record['energy_kcal_mol'] - energy),
                       'gradient_max_abs_error': float(np.max(np.abs(np.asarray(record['gradient']) - gradient))),
                       'hessian_max_abs_error': float(np.max(np.abs(compiled_hessian - hessian))),
                       'compiled_gradient_fd_max_abs_error': record['gradient_fd_max_abs_error'],
                       'compiled_hessian_fd_max_abs_error': record['hessian_fd_max_abs_error']}
        assert differences['energy_abs_error_kcal_mol'] < 1.0e-10
        assert differences['gradient_max_abs_error'] < 1.0e-10
        assert differences['hessian_max_abs_error'] < 1.0e-9
        assert differences['compiled_gradient_fd_max_abs_error'] < 1.0e-6
        assert differences['compiled_hessian_fd_max_abs_error'] < 1.0e-6
        report['compiled_plugin_checks'][name] = differences
        if name.startswith('off_valley'):
            continue
        eigenvalues = eigh(compiled_hessian, eigvals_only=True)
        index = int(np.count_nonzero(eigenvalues < -1.0e-7))
        expected = 2 if name == 'index2_center' else int(name.startswith('saddle'))
        assert index == expected
        assert np.linalg.norm(gradient) < 1.0e-10
        report['stationary_points'][name] = {'energy_kcal_mol': energy,
                 'gradient_norm': float(np.linalg.norm(gradient)), 'hessian_index': index,
                 'lowest_eigenvalues': eigenvalues[:4].tolist(), 'highest_eigenvalue': float(eigenvalues[-1]),
                 'latent_uv': benchmark.to_latent(coordinates)[:2].tolist()}
    stationary = benchmark.stationary_points()
    for name in ['saddle_upper', 'saddle_lower']:
        saddle = stationary[name]
        eigenvalues, eigenvectors = eigh(benchmark.evaluate(saddle, True)[2], subset_by_index=[0, 0])
        branches = []
        for sign in [-1.0, 1.0]:
            start = saddle + sign * 1.0e-3 * eigenvectors[:, 0]
            def gradient_event(flow_time, coordinates):
                return np.linalg.norm(benchmark.evaluate(coordinates)[1]) - 1.0e-8
            gradient_event.terminal = True
            gradient_event.direction = -1
            solution = solve_ivp(lambda flow_time, coordinates: -benchmark.evaluate(coordinates)[1],
                                 (0.0, 100.0), start, rtol=1.0e-9, atol=1.0e-11, max_step=0.02,
                                 events=gradient_event)
            endpoint = solution.y[:, -1]
            distances = {endpoint_name: float(np.linalg.norm(endpoint - stationary[endpoint_name]))
                         for endpoint_name in ['minimum_A', 'minimum_B']}
            match = min(distances, key=distances.get)
            energies = np.array([benchmark.evaluate(frame)[0] for frame in solution.y.T])
            record = {'sign': sign, 'matched_endpoint': match, 'endpoint_distances': distances,
                      'final_gradient_norm': float(np.linalg.norm(benchmark.evaluate(endpoint)[1])),
                      'flow_parameter_end': float(solution.t[-1]), 'function_evaluations': int(solution.nfev),
                      'event_converged': bool(solution.t_events[0].size),
                      'largest_sampled_energy_increase_kcal_mol': float(np.max(np.diff(energies)))}
            assert record['event_converged'] and distances[match] < 1.0e-6
            assert record['largest_sampled_energy_increase_kcal_mol'] < 1.0e-10
            branches.append(record)
        assert {branch['matched_endpoint'] for branch in branches} == {'minimum_A', 'minimum_B'}
        report['downhill_connectivity'][name] = branches
    report['validation_passed'] = True
    (WORK / 'validation.json').write_text(json.dumps(report, indent=2) + '\n')
    return report
