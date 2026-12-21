"""Independent, standard-library-only squared-distance verifier.

The basis index i is a two-bit mask: bit 0 is sqrt(3), bit 1 is sqrt(11).
Multiplication XORs those masks and replaces shared radicals by 3 or 11.
The four basis elements are linearly independent over Q, so distances can
be grouped by their coefficient tuples without numerical approximation.
"""
import itertools
import json
from pathlib import Path


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def square(a):
    out = [0, 0, 0, 0]
    for i, j in itertools.product(range(4), repeat=2):
        shared = i & j
        multiplier = (3 if shared & 1 else 1) * (11 if shared & 2 else 1)
        out[i ^ j] += a[i] * a[j] * multiplier
    return tuple(out)


def count(p):
    n = len(p)
    assert n == 13
    neighbors = [set() for _ in p]
    for i, j in itertools.combinations(range(n), 2):
        d = add(square(sub(p[i][0], p[j][0])), square(sub(p[i][1], p[j][1])))
        assert d != (0, 0, 0, 0), (i, j)
        neighbors[i].add(d)
        neighbors[j].add(d)
    return [len(row) for row in neighbors]


def main():
    data = json.loads(Path(__file__).with_name('coordinates.json').read_text())
    for name, row in data.items():
        R = count(row['points'])
        if 'expected_R' in row:
            assert R == row['expected_R'], (name, R)
        assert len(set(R)) == row['expected_distinct_counts'], (name, R)
        print(name, 'R =', R, 'spectrum =', sorted(set(R)))


if __name__ == '__main__':
    main()
