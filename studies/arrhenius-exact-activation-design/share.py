"""Rational enclosures of phase-power shares from exact two-phase readings."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"two-phase-exact-contrast-queries"))
from contrast import disk_data, factor, params, reduce_data  # noqa: E402


def add(*polys):
    result = [F(0)]*max(map(len, polys))
    for p in polys:
        for j, c in enumerate(p):
            result[j] += c
    return result


def scale(x, p):
    return [x*c for c in p]


def mul(p, q):
    product = [F(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            product[i+j] += a*b
    return product


def lift(c, b, db, state):
    """Propagate value and log-contrast derivative of (c+b*Y)/(1+c*b*Y)."""
    n, q, dn, dq = state
    v = scale(b, n)
    dv = add(scale(db, n), scale(b, dn))
    return add(scale(c, q), v), add(q, scale(c, v)), add(scale(c, dq), dv), add(dq, scale(c, dv))


def peak(p):
    """Exact maximum of a quadratic on [-1,1]."""
    if any(p[3:]):
        raise ArithmeticError("cubic cancellation failed")
    a, b, c = (p+[F(0)]*3)[:3]
    if c < 0 and abs(b) < -2*c:
        return a-b*b/(4*c)
    return a+abs(b)+c


def pair_of_quadratics(t, p, w, dt, dw, steps, forced, sign):
    if forced is None:
        g = sign*dw/(1-w*w)
        state = ([F(0), F(1)], [F(1)], [g, F(0), -g], [F(0)])
    else:
        state = ([forced], [F(1)], [F(0)], [F(0)])
    for c, b, db in reversed(steps):
        state = lift(c, b, db, state)
    n, q, dn, dq = lift(p, w, dw, state)
    v = scale(t, n)
    dv = add(scale(dt, n), scale(t, dn))
    den = add(mul(q, q), scale(-1, mul(v, v)))
    num = add(scale(F(1, 2), den), scale(2, mul(dv, q)), scale(-2, mul(v, dq)))
    if peak(scale(-1, den)) >= 0 or any(num[3:]):
        raise ArithmeticError("invalid rational derivative")
    return num[:3], den[:3]


def upper_box(curves, sign, bits):
    def boundary(m):
        return max(peak(add(scale(sign, p), scale(-m, q))) for p, q in curves)

    lo, hi = (F(0), F(1)) if sign > 0 else (F(-1), F(0))
    if boundary(lo) < 0 or boundary(hi) > 0:
        raise ArithmeticError("share outside [0,1]")
    for _ in range(bits):
        mid = (lo+hi)/2
        gap = boundary(mid)
        if gap == 0:
            return mid, mid
        if gap > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def share_boxes(readings, t0, fraction, degree, bits=64):
    """Return rational lower/upper brackets for the minimum and maximum shares."""
    if not isinstance(bits, int) or bits < 1:
        raise ValueError("bits must be a positive integer")
    t, _, p, w = params(t0, fraction, degree)
    dt = -(1-t*t)/4
    dw = degree*t**(degree-1)*dt
    values = disk_data(readings, fraction, degree)
    steps, forced = [], None
    while values:
        node = next(iter(values))
        c = values[node]
        values = reduce_data(values, node)
        if values is None:
            forced = c
            break
        steps.append((c, factor(w, node), (1-node*node)*dw/(1-w*node)**2))
    curves = [pair_of_quadratics(t, p, w, dt, dw, steps, forced, sign) for sign in (-1, 1)]
    lo, hi = upper_box(curves, -1, bits)
    return (-hi, -lo), upper_box(curves, 1, bits)
