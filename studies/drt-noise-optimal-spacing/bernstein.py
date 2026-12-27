"""Small exact bivariate polynomial and Bernstein box verifier, standard library."""
from fractions import Fraction as F
from math import comb, lcm


class Poly:
    """Sparse power coefficients (i, j) for the two input coordinates."""
    def __init__(self, terms):
        if not isinstance(terms, dict):
            terms = {(0, 0): terms}
        self.terms = {key: F(v) for key, v in terms.items() if v}

    def __add__(self, other):
        new = self.terms.copy()
        for key, val in poly(other).terms.items():
            new[key] = new.get(key, 0) + val
        return Poly(new)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -v for key, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        new = {}
        right = poly(other).terms
        for (i, j), a in self.terms.items():
            for (k, h), b in right.items():
                key = i + k, j + h
                new[key] = new.get(key, 0) + a * b
        return Poly(new)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        ans = Poly(1)
        for _ in range(n):
            ans *= self
        return ans

    def __call__(self, x, y):
        return sum(a * x ** i * y ** j for (i, j), a in self.terms.items())

    def __eq__(self, other):
        return self.terms == poly(other).terms


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})


def transform(n, a, b):
    """Map coefficients of t^i to degree-n Bernstein coefficients over [a,b]."""
    return [[sum(comb(i, j) * F(comb(k, j), comb(n, j)) * a ** (i - j) * (b - a) ** j
                 for j in range(min(k, i) + 1)) for i in range(n + 1)]
            for k in range(n + 1)]


def grid(p, rect):
    """Return a common positive integer multiple of the tensor Bernstein grid."""
    u, v, a, b = map(F, rect)
    n = max(i for i, _ in p.terms)
    m = max(j for _, j in p.terms)
    tx, ty = transform(n, u, v), transform(m, a, b)
    tmp = [[sum(row[i] * p.terms.get((i, j), 0) for i in range(n + 1))
            for j in range(m + 1)] for row in tx]
    data = [[sum(r * z for r, z in zip(line, row)) for row in ty] for line in tmp]
    scale = lcm(*(t.denominator for line in data for t in line))
    return [[int(t * scale) for t in line] for line in data]


def halves(row):
    """de Casteljau at 1/2. Both children are scaled by 2^degree."""
    left, right = [], []
    while row:
        left.append(row[0] << (len(row) - 1))
        right.append(row[-1] << (len(row) - 1))
        row = [x + y for x, y in zip(row, row[1:])]
    return left, right[::-1]


def split(table, axis):
    if axis == 0:
        a, b = split(list(zip(*table)), 1)
        return list(zip(*a)), list(zip(*b))
    return list(zip(*(halves(line) for line in table)))


def positive(table):
    return all(min(line) > 0 for line in table)


def prove(candidates, rect, axis=0, univariate=False):
    """Certify that at least one candidate conjunction holds on each leaf."""
    init = [[grid(p, rect) for p in tests] for tests in candidates]
    pending = [(init, 0)]
    deepest = leaves = 0
    while pending:
        groups, depth = pending.pop()
        if any(all(positive(table) for table in group) for group in groups):
            deepest = max(deepest, depth)
            leaves += 1
            continue
        assert depth < 96, "insufficient certificate"
        coord = axis if univariate else (axis + depth) % 2
        children = [list(zip(*(split(table, coord) for table in group))) for group in groups]
        pending.extend((child, depth + 1) for child in zip(*children))
    return leaves, deepest
