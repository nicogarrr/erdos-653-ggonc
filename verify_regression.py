"""Independent spot checks of the layout relabeling and Gaussian implementation.

Relabeling coverage is exhaustive for all label and pair-list sizes used in
n=13. Gaussian equivalence is checked on a deterministic sample; this is a
regression guard, not a substitute for the proof replay.
"""
from itertools import combinations, permutations, product
from random import Random
from sympy import Matrix, Rational
from core import unique_edges
from generic_x import layouts, gauss, x
from exception_x import linear, conv


def orbit_key(seq, anchored):
    fixed = tuple(range(anchored))
    options = []
    for perm in permutations(range(anchored, 4)):
        p = fixed + perm
        options.append(tuple(tuple(sorted((p[a], p[b]))) for a, b in seq))
    return min(options)


def orbit_test():
    edges = list(combinations(range(4), 2))
    for n, anchored in product((4, 5), (1, 2, 3)):
        assert ({orbit_key(p, anchored) for p in product(edges, repeat=n)} ==
                {orbit_key(p, anchored) for p in unique_edges([edges]*n, range(anchored,4))})
    print('complete free-label orbit coverage (4 and 5 cells; 1, 2 and 3 anchors)')


def rank_test():
    rng = Random(65313)
    nr = 0
    for j,z in product(range(6), repeat=2):
        mats = list(layouts((j,), z))
        for _,_,M in rng.sample(mats,10):
            _,ex,bad = gauss(M)
            for v in (Rational(-2,3), Rational(2,3), Rational(3,2)):
                p = x.numer - v
                a = Matrix([[Rational(conv(p,c)) for c in row] for row in M]);
                _,piv = a.rref()
                special = linear(p, M)
                assert (special is None) == (7 in piv)
                assert special is None or len(special)==len(piv)
                if all(f(v) for f in ex) and bad:
                    assert 7 in piv
                nr += 1
    print(nr, 'rational specializations checked against a separate rref implementation')


if __name__=='__main__':
    orbit_test()
    rank_test()
