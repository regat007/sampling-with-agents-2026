import argparse
import json
from pathlib import Path
import numpy as np


def energy(coordinates):
    total = 0.0
    for first in range(len(coordinates)):
        displacement = coordinates[first+1:] - coordinates[first]
        squared_distance = np.sum(displacement*displacement, axis=1)
        if np.any(squared_distance <= 0):
            raise ValueError('Coincident atoms are not valid LJ coordinates.')
        inverse_sixth = squared_distance ** -3
        total += float(np.sum(4*(inverse_sixth**2-inverse_sixth)))
    return total


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Untruncated LJ energy. Input is 38 rows of x y z in sigma units, no XYZ header.')
    parser.add_argument('coordinates', type=Path)
    arguments = parser.parse_args()
    points = np.loadtxt(arguments.coordinates)
    if points.shape != (38, 3) or not np.isfinite(points).all():
        raise ValueError('Expected 38 finite Cartesian triplets.')
    calculated = energy(points)
    print(json.dumps({'energy_over_epsilon': calculated, 'source_global_minimum_over_epsilon': -173.928427,
                      'warning': 'Reduced LJ units, not kcal/mol; choose physical epsilon before conversion. Energy alone does not validate a path or rate.'}, indent=2))
