"""Rational interval existence proof and rounded-design checks. Python 3.10+."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"two-phase-interval-envelopes"))
from envelopes import envelopes  # noqa: E402

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate.")

Q = F(1001,1000)
TAU = (Q-1)/(Q+1)
TOP = F(2,3)
RADIUS = F(1,10**24)

# Signed roots in the w coordinate, followed by free contacts in t.
CASES = {
    1: ("0.654367066702289986534823109 0.556157163532812510530249855 "
        "0.362998146315962501032447155 -0.128687338059669866561008082",
        "0.617479815537832704405541224 0.470971007833704032132987292 "
        "0.231900936294447489444775994"),
    2: ("0.427129125822781044431625842 0.295509490213853818803372311 "
        "-0.0199106906182527438659356414",
        "0.613485137930176938643489168 0.434015524524244604890239619"),
}


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __post_init__(self):
        assert isinstance(self.lo, F) and isinstance(self.hi, F) and self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        b = box(other)
        p = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.lo*b.hi > 0
        return self*Interval(1/b.hi, 1/b.lo)

    def __rtruediv__(self, other):
        return box(other)/self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        return prod([self]*n, start=box(1))

    def __abs__(self):
        return max(abs(self.lo), abs(self.hi))


def box(x):
    return x if isinstance(x, Interval) else Interval(F(x), F(x))


def inverse(matrix):
    n = len(matrix)
    rows = [r+[F(i == j) for j in range(n)] for i, r in enumerate(matrix)]
    for j in range(n):
        k = next(k for k in range(j,n) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        pivot = [x/rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x,y in zip(rows[i],pivot,strict=True)]
        rows[j] = pivot
    assert all(rows[i][:n] == [int(i == j) for j in range(n)] for i in range(n))
    return [r[n:] for r in rows]


def evaluate(d, roots, t):
    w = t**d
    A = t**(d+1)*prod((w-z)/(1-w*z) for z in roots)
    L = F(d+1,d)/w+sum(1/(w-z)+z/(1-w*z) for z in roots)
    return A, L


def equations(d, args):
    n = (len(args)+1)//2
    roots, contacts = args[:n], [TOP]+args[n:]
    values, jac = [], []
    for i,t in enumerate(contacts):
        w = t**d
        dw = d*t**(d-1)
        A, L = evaluate(d, roots, t)
        values.append(A-(-1)**i*TAU)
        row = [A*(-1/(w-z)+w/(1-w*z)) for z in roots]
        row += [A*L*dw if i == j else F(0) for j in range(1,n)]
        jac.append(row)
        if i:
            values.append(L)
            row = [1/(w-z)**2+1/(1-w*z)**2 for z in roots]
            grad = -F(d+1,d)/w**2+sum(z*z/(1-w*z)**2-1/(w-z)**2 for z in roots)
            row += [grad*dw if i == j else F(0) for j in range(1,n)]
            jac.append(row)
    return values, jac


def dot(xs, ys):
    return sum(x*y for x,y in zip(xs,ys,strict=True))


def prove(d):
    rs, ts = [list(map(F, s.split())) for s in CASES[d]]
    n = len(rs)
    assert len(ts) == n-1
    center = rs+ts
    region = [Interval(x-RADIUS,x+RADIUS) for x in center]
    val, jac = equations(d, center)
    inv = inverse(jac)
    _, jbox = equations(d, region)
    step = max(abs(dot(row, val)) for row in inv)
    bound = max(sum(abs(int(i == j)-dot(row, col))
                    for j,col in enumerate(zip(*jbox, strict=True)))
                for i,row in enumerate(inv))
    assert bound < F(1,2) and step < RADIUS/4

    roots = region[:n]
    nodes = [box(TOP)]+region[n:]
    assert -1 < roots[-1].lo <= roots[-1].hi < 0
    for i in range(n-1):
        assert 0 < nodes[i+1].lo and (nodes[i+1]**d).hi < roots[i].lo
        assert roots[i].hi < (nodes[i]**d).lo
    print(f"degree {d}, {n} required reads; contraction < 1/2 in radius 1e-24, "
          "center displacement < radius/4; strict interlacing")
    return roots, [TOP]+ts


def print_enclosure(label, z):
    n = 10**18
    k = z.lo*n//1
    assert F(k,n) < z.lo <= z.hi < F(k+1,n)
    print(f"  {label} in ({k}, {k+1}) x 1e-18")


def rounded_rule(d, digits=10):
    scale = 10**digits
    ts = [TOP]+[F(round(F(s)*scale), scale) for s in CASES[d][1].split()]
    rows = [(t,(1-t)/(1+t)/Q,(1-t)/(1+t)*Q) for t in ts]
    return ts, envelopes(rows, F(1,2), d)


def check(d):
    roots, exact_centers = prove(d)
    ts, (low, high) = rounded_rule(d)
    assert ts[0] == exact_centers[0] and len(ts) == len(roots)
    print("  rounded design t:", *ts)
    for t in (F(3,4), F(4,5)):
        A, L = evaluate(d, roots, t)
        assert 0 < A.lo <= A.hi < 1 and L.lo > 0
        ratio = (1+A)/(1-A)
        share = (1-t*t)*A*L*d*t**(d-1)/(2*(1-A*A))
        print(f"  target x={((1-t)/(1+t))**2}")
        print_enclosure("multiplicative factor", ratio)
        print_enclosure("share radius", share)

        kmin, wmax = low.evaluate(t)
        kmax, wmin = high.evaluate(t)
        approx = kmax*(1+t)/(1-t)
        assert kmin*kmax == ((1-t)/(1+t))**2 and wmin+wmax == 1
        assert ratio.lo <= approx < ratio.lo+F(1,10**16)
        assert share.lo <= wmax-F(1,2) < share.lo+F(1,10**16)
        print("  10-decimal interior settings within 1e-16 of both limits")


if __name__ == "__main__":
    for degree in CASES:
        check(degree)
