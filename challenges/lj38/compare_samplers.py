import argparse
import csv
import json
import platform
import subprocess
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
FIRST, SECOND = np.triu_indices(38, 1)
REFERENCE = -173.92842659


class BudgetReached(Exception):
    pass


def potential(flat, gradient=False):
    positions = np.asarray(flat).reshape(38, 3)
    displacement = positions[FIRST] - positions[SECOND]
    squared = np.einsum('ij,ij->i', displacement, displacement)
    if np.any(squared < 1e-14):
        return (1e100, np.zeros_like(flat)) if gradient else 1e100
    inverse_six = squared ** -3
    energy = float(4*np.sum(inverse_six**2-inverse_six))
    if not gradient:
        return energy
    pair_force = (24*(inverse_six-2*inverse_six**2)/squared)[:, None]*displacement
    derivative = np.zeros_like(positions)
    np.add.at(derivative, FIRST, pair_force)
    np.add.at(derivative, SECOND, -pair_force)
    return energy, derivative.reshape(-1)


class Objective:
    def __init__(self, limit):
        self.limit = limit
        self.calls = 0
        self.best_energy = float('inf')
        self.best_positions = None
        self.first_hit = None
        self.trace = []

    def __call__(self, flat, gradient=False):
        if self.calls >= self.limit:
            raise BudgetReached()
        self.calls += 1
        positions = np.asarray(flat).reshape(38, 3)
        centered = positions - positions.mean(axis=0)
        radius = np.linalg.norm(centered, axis=1)
        if radius.max() > 3.0:
            result = (1e90, np.zeros(np.asarray(flat).shape)) if gradient else 1e90
            return result
        result = potential(np.asarray(flat), gradient)
        energy = result[0] if gradient else result
        if energy < self.best_energy:
            self.best_energy = energy
            self.best_positions = positions.copy()
            if energy < REFERENCE + 1e-3 and self.first_hit is None:
                self.first_hit = self.calls
        if self.calls == 1 or self.calls % 100 == 0:
            self.trace.append((self.calls, self.best_energy))
        return result


def relax(objective, positions, maxiter=500):
    return minimize(lambda flat: objective(flat, True), positions.reshape(-1), jac=True,
                    method='L-BFGS-B', options={'maxiter': maxiter, 'gtol': 1e-6, 'ftol': 1e-12, 'maxls': 25})


def metropolis(objective, positions, rng, method, search_budget):
    replicas = 8 if method == 'replica_exchange' else 1
    configurations = np.repeat(positions[None, :, :], replicas, axis=0)
    temperatures = np.geomspace(0.08, 0.4, replicas) if replicas > 1 else np.array([0.18])
    energies = np.array([objective(points.reshape(-1)) for points in configurations])
    accepted = 0
    proposals = 0
    exchange_attempts = 0
    exchange_accepts = 0
    iteration = 0
    while objective.calls < search_budget:
        for replica in range(replicas):
            if objective.calls >= search_budget:
                break
            temperature = temperatures[replica]
            if method == 'simulated_annealing':
                fraction = objective.calls / search_budget
                temperature = 0.4*(0.02/0.4)**fraction
            proposal = configurations[replica].copy()
            proposal[rng.integers(38)] += rng.normal(scale=0.09, size=3)
            proposal -= proposal.mean(axis=0)
            candidate = objective(proposal.reshape(-1))
            proposals += 1
            if np.log(rng.random()) < -(candidate-energies[replica])/temperature:
                configurations[replica] = proposal
                energies[replica] = candidate
                accepted += 1
        iteration += 1
        if replicas > 1 and iteration % 20 == 0:
            parity = (iteration // 20) % 2
            for lower in range(parity, replicas-1, 2):
                higher = lower + 1
                exchange_attempts += 1
                log_ratio = (1/temperatures[lower]-1/temperatures[higher])*(energies[lower]-energies[higher])
                if np.log(rng.random()) < log_ratio:
                    configurations[[lower, higher]] = configurations[[higher, lower]]
                    energies[[lower, higher]] = energies[[higher, lower]]
                    exchange_accepts += 1
    return {'acceptance': accepted/max(proposals, 1), 'exchange_acceptance': exchange_accepts/max(exchange_attempts, 1)}


def basin_hopping(objective, positions, rng, search_budget, step=0.3, temperature=0.8):
    accepted = 0
    cycles = 0
    current = relax(objective, positions)
    positions = current.x.reshape(38, 3)
    current_energy = float(current.fun)
    while objective.calls < search_budget:
        proposal = positions + rng.normal(scale=step, size=positions.shape)
        proposal -= proposal.mean(axis=0)
        try:
            candidate = relax(objective, proposal)
        except BudgetReached:
            break
        cycles += 1
        if np.log(rng.random()) < -(candidate.fun-current_energy)/temperature:
            positions = candidate.x.reshape(38, 3)
            current_energy = float(candidate.fun)
            accepted += 1
    return {'acceptance': accepted/max(cycles, 1), 'cycles': cycles}


def validate():
    global_positions = np.loadtxt(ROOT / 'data' / '38.txt')
    icosahedral = np.loadtxt(ROOT / 'data' / '38i.txt')
    assert abs(potential(global_positions.reshape(-1))-REFERENCE) < 2e-6
    assert abs(potential(icosahedral.reshape(-1))+173.252378) < 2e-6
    shifted = global_positions + [7, -3, 2]
    assert abs(potential(shifted.reshape(-1))-REFERENCE) < 2e-6
    rng = np.random.default_rng(123)
    sample = icosahedral.reshape(-1) + rng.normal(scale=0.005, size=114)
    _, analytical = potential(sample, True)
    for index in [0, 5, 33, 80, 110]:
        forward, backward = sample.copy(), sample.copy()
        forward[index] += 1e-6
        backward[index] -= 1e-6
        numerical = (potential(forward)-potential(backward))/2e-6
        assert abs(numerical-analytical[index]) < 1e-5
    return {'global_minimum_check': potential(global_positions.reshape(-1)),
            'icosahedral_check': potential(icosahedral.reshape(-1)), 'gradient_checks': 'passed'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--seeds', type=int, default=5)
    parser.add_argument('--budget', type=int, default=30000)
    parser.add_argument('--bh-step', type=float, default=0.3)
    parser.add_argument('--bh-temperature', type=float, default=0.8)
    parser.add_argument('--methods', nargs='+', default=['metropolis', 'simulated_annealing', 'replica_exchange', 'basin_hopping'])
    parser.add_argument('--output', default='outputs/runs')
    arguments = parser.parse_args()
    checks = validate()
    output = ROOT / arguments.output
    output.mkdir(parents=True, exist_ok=True)
    try:
        docker = subprocess.run(['docker', '--version'], capture_output=True, text=True, timeout=20)
        docker_status = docker.stdout + docker.stderr
    except FileNotFoundError:
        docker_status = 'Docker executable not installed. David Wales container and OPTIM/PATHSAMPLE examples were not run.'
    rows = []
    icosahedral = np.loadtxt(ROOT / 'data' / '38i.txt')
    for seed in range(arguments.seeds):
        initial = icosahedral + np.random.default_rng(1000+seed).normal(scale=0.08, size=(38, 3))
        initial -= initial.mean(axis=0)
        for method in arguments.methods:
            rng = np.random.default_rng(5000+seed)
            objective = Objective(arguments.budget)
            started = time.perf_counter()
            details = {}
            try:
                if method == 'basin_hopping':
                    details = basin_hopping(objective, initial.copy(), rng, arguments.budget, arguments.bh_step, arguments.bh_temperature)
                else:
                    details = metropolis(objective, initial.copy(), rng, method, arguments.budget)
            except BudgetReached:
                pass
            search_best = objective.best_energy
            search_hit = objective.first_hit
            objective.limit = objective.calls + 1500
            quench = None
            try:
                quench = relax(objective, objective.best_positions.copy(), maxiter=1000)
            except BudgetReached:
                pass
            row = {'method': method, 'seed': seed, 'search_budget': arguments.budget,
                   'search_best_E_over_epsilon': search_best, 'quenched_best_E_over_epsilon': objective.best_energy,
                   'gap_over_epsilon': objective.best_energy-REFERENCE, 'fcc_energy_hit': objective.best_energy < REFERENCE+1e-3,
                   'search_first_hit': search_hit, 'total_evaluations': objective.calls,
                   'quench_converged': bool(quench is not None and quench.success),
                   'seconds': time.perf_counter()-started, **details}
            rows.append(row)
            np.savetxt(output / f'{method}_seed{seed}_best.txt', objective.best_positions)
            (output / f'{method}_seed{seed}_trace.json').write_text(json.dumps(objective.trace), encoding='utf-8')
            (output / 'runs.json').write_text(json.dumps(rows, indent=2), encoding='utf-8')
            print(json.dumps(row), flush=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (output / 'runs.csv').open('w', newline='', encoding='utf-8-sig') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (output / 'protocol.json').write_text(json.dumps({'checks': checks, 'docker': docker_status,
        'python': platform.python_version(), 'numpy': np.__version__, 'arguments': vars(arguments),
        'purpose': 'Finite-budget global-optimisation screen from perturbed icosahedral starts, NOT an equilibrium or kinetic benchmark',
        'units': 'Reduced LJ units epsilon=sigma=kB=1; no physical kcal/mol mapping exists without epsilon.',
        'confinement': 'Hard maximum atom distance 3 sigma from instantaneous centre of geometry, applied to all objective evaluations.',
        'budget': 'Same search energy/gradient-call budget; final best structure relaxed with at most 1500 extra calls. A joint energy+gradient call counts as one: not a hardware-cost equivalence.',
        'limitations': 'Single prechosen parameter setting per method, 5 seeds, short budget, no tuning study. LJ38 success assessed by energy tolerance, not permutation-invariant structural proof. No physical rates inferred.'}, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
