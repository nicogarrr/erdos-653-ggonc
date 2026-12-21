from itertools import product
from z3 import RealVal, simplify, is_algebraic_value, is_rational_value, is_true

CELLS = list(product(range(2), range(3)))


def unique_edges(options, free):
    """Choose a representative by first occurrence of interchangeable free labels."""
    for edges in product(*options):
        seen = []
        for edge in edges:
            for label in edge:
                if label in free and label not in seen:
                    seen.append(label)
        if seen == list(free)[:len(seen)]:
            yield edges


def check_nums(u, v, w, singles, signs):
    one, zero = RealVal(1), RealVal(0)
    p = [(zero, zero), (one, zero)]
    for cell, (i, j) in enumerate(CELLS):
        r = [one, u][i]
        s = [one, v, w][j]
        x = simplify((r - s + 1) / 2)
        h = simplify((r - x*x)**RealVal('1/2'))
        if not (is_rational_value(h) or is_algebraic_value(h)):
            raise ValueError(h)
        sides = [signs[singles.index(cell)]] if cell in singles else [-1, 1]
        p.extend((x, simplify(side*h)) for side in sides)
    counts = []
    for i, (x, y) in enumerate(p):
        squared = [simplify((x-xx)**2+(y-yy)**2) for j, (xx, yy) in enumerate(p) if j != i]
        classes = []
        for d in squared:
            if not any(is_true(simplify(d == e)) for e in classes):
                classes.append(d)
        counts.append(len(classes))
    return counts
