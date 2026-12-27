"""Rational enclosure for the two-frequency band problem. Python 3.10+.

No LP, floating-point root solver or internet access is needed for this replay.
"""
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O.")


class I:
    """Closed rational intervals. Each elementary operation encloses the full range."""

    def __init__(self, a, b=None):
        self.lo, self.hi = F(a), F(a if b is None else b)
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        y = interval(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = interval(other)
        v = [a * b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = interval(other)
        assert y.lo * y.hi > 0
        return self * I(1 / y.hi, 1 / y.lo)

    def __rtruediv__(self, other):
        return interval(other) / self

    def __abs__(self):
        return I(0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi)),
                 max(abs(self.lo), abs(self.hi)))

    def inside(self, a, b):
        return F(a) < self.lo <= self.hi < F(b)


def interval(x):
    return x if isinstance(x, I) else I(x)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def inverse(matrix):
    n = len(matrix)
    rows = [list(map(F, r)) + [F(i == j) for j in range(n)] for i, r in enumerate(matrix)]
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[k] = rows[k], rows[j]
        row = [x / rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], row)]
        rows[j] = row
    return [r[n:] for r in rows]


def deriv(poly):
    return [j * u for j, u in enumerate(poly) if j]


def val(poly, x):
    y = 0
    for u in reversed(poly):
        y = y * x + u
    return y


def gap_poly(z, band, sign):
    """P-(band-sign*E)Q and its first five partials, in compact band coordinates."""
    s, E, p1, p2, p3, *_ = z
    k = band - sign * E
    v = E - 1 - k
    rows = [
        [1 + E - k, p1, p2 - 2 * s * k, p3, s * s * v],
        [0, 0, -2 * k, 0, 2 * s * v],
        [1 + sign, 0, 2 * s * sign, 0, s * s * (1 + sign)],
        [0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0],
    ]
    return rows if band == 1 else [p[::-1] for p in rows]


def equations(z, a):
    values, jac = [], []
    # 0 and infinity are built into the numerator. The three interior nodes
    # each have one value equation and one stationarity equation.
    for band, sign, j in [(1, 1, 5), (1, -1, 6), (1, 1, None),
                          (-1, -1, None), (-1, 1, 7)]:
        x = a if j is None else z[j]
        polys = gap_poly(z, band, sign)
        for _ in range(1 if j is None else 2):
            raw = [val(p, x) for p in polys]
            values.append(raw[0])
            row = raw[1:] + [0, 0, 0]
            polys = [deriv(p) for p in polys]
            if j is not None:
                row[j] = val(polys[0], x)
            jac.append(row)
    return values, jac


def root_box(center, radius, a):
    """Prove a unique zero by a strict contraction on a rational box."""
    f, J0 = equations(center, a)
    B = inverse(J0)
    box = [I(x - radius, x + radius) for x in center]
    _, J = equations(box, a)
    for i, row in enumerate(B):
        bound = sum(abs(interval(int(i == j) - dot(row, col))).hi
                    for j, col in enumerate(zip(*J)))
        assert bound < 1 and abs(dot(row, f)) + radius * bound < radius
    return box


def quotient(poly, root):
    # At the certified zero the remainder vanishes by an equation or identity.
    acc = [poly[-1]]
    for u in poly[-2:0:-1]:
        acc.append(u + root * acc[-1])
    return acc[::-1]


def envelope(z, a):
    c, d, h = z[5:]
    assert 0 < c.lo < c.hi < d.lo < d.hi < a and h.inside(0, a)
    # Remove all exact contacts. (x-a) is negative in either compact interval.
    for band, sign, factors, orientation in [
        (1, -1, (0, d, d), 1), (1, 1, (c, c, a), -1),
        (-1, -1, (0, a), -1), (-1, 1, (h, h), 1)
    ]:
        p = gap_poly(z, band, sign)[0]
        for t in factors:
            p = quotient(p, t)
        for j in range(32):
            assert (val(p, I(j * a / 32, (j + 1) * a / 32)) * (sign * orientation)).lo > 0


def supports(z, a):
    s, E, *_, c, d, h = z
    nodes = [I(0), c, d, I(a), I(1 / a), 1 / h, None]
    slopes = []
    for start in (0, 1):
        W = nodes[start:start + 6]
        abc, norm = [0, 0, 0], 0
        for i, t in enumerate(W):
            if t is None:
                weight, vec = I(1), [0, 0, 1]
            else:
                weight = 1 / abs(prod(t - u for u in W if u is not t and u is not None))
                square = t * t
                vec = [1, square, square * square]
            g = 1 if i + start <= 3 else -1
            sign = (-1) ** (i + start + 1)
            abc = [v + weight * (g * sign - E) * basis for v, basis in zip(abc, vec)]
            norm += weight * dot(vec, [1, 2 * s, s * s])
        A, B, C = abc
        assert B.lo > 0 and norm.lo > 0
        if start == 0:
            assert C.lo > 0
        else:
            assert C.hi < 0 and (A + 2 * B + C).lo > 0
        slopes.append(((2 * B + 2 * s * C) / norm, B / norm))
    assert slopes[0][0].lo > 0 > slopes[1][0].hi
    return slopes


CENTER = list(map(F, """
3.258194310198007365624010954379750501
0.080402941268036812752205092517392590
-3.227623908548179541045819110217033254
23.873705541895067171908783392257489921
-14.376172698245793963548271756429375828
0.106601627612146680101233590373463890
0.335743964840988528684582745277875367
0.239585640068474504900678639091101008
""".split()))


def main():
    a = F(1, 2)
    z = root_box(CENTER, F(1, 10**30), a)
    s, E = z[:2]
    assert E.inside("0.08040294126803681", "0.08040294126803682")
    assert s.inside(F("1.80504689972255495")**2, F("1.80504689972255496")**2)
    print("unique zero in radius 1e-30; 0.08040294126803681 < E < 0.08040294126803682")
    envelope(z, a)
    print("four sign inequalities; seven contacts, no extra zeros")
    supports(z, a)
    print("two six-node inequalities cover all frequency pairs up to inversion")
    print("1.80504689972255495 < limiting scaled frequency < 1.80504689972255496")


if __name__ == "__main__":
    main()
