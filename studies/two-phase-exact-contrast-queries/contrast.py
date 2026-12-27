"""Exact Schur recursion. Use fractions.Fraction arguments in disk coordinate t."""
from fractions import Fraction as F
from math import prod


def contrast(t):
    t = F(t)
    if not -1 < t < 1:
        raise ValueError("t must be strictly between -1 and 1")
    return ((1-t)/(1+t))**2


def params(t, fraction, degree):
    t, f = F(t), F(fraction)
    if degree not in (1, 2) or not 0 < f < 1:
        raise ValueError("degree 1 (directional) or 2 (isotropic), 0 < fraction < 1")
    contrast(t)
    return t, (1-t)/(1+t), 1-2*f, t**degree


def response(t, fraction, degree, value):
    """Map P(w) to h(x); degree is the power in w=t**degree."""
    t, s, p, w = params(t, fraction, degree)
    y = F(value)
    if abs(y) > 1:
        raise ValueError("Schur value outside [-1,1]")
    g = t*(p+w*y)/(1+p*w*y)
    return s*(1+g)/(1-g)


def inverse(t, fraction, degree, h):
    t, s, p, w = params(t, fraction, degree)
    h = F(h)
    if not t or h <= 0:
        raise ValueError("need a nonunit contrast and positive response")
    q = (h-s)/(t*(h+s))
    if abs(q) > 1:
        raise ValueError("response outside unconstrained bounds")
    y = (q-p)/(w*(1-p*q))
    if abs(y) > 1:
        raise ValueError("response outside fixed-fraction bounds")
    return y


def disk_data(readings, fraction, degree):
    values = {}
    for t, h in readings:
        _, _, _, w = params(t, fraction, degree)
        if not w:
            if h != 1:
                raise ValueError("h(1) must equal one")
            continue
        y = inverse(t, fraction, degree, h)
        if w in values and y != values[w]:
            raise ValueError("conflicting repeated or reciprocal readings")
        values[w] = y
    return values


def factor(w, node):
    return (w-node)/(1-w*node)


def reduce_data(values, node):
    """Remove one Schur value. Return None when the remainder is forced."""
    c = values[node]
    if abs(c) > 1:
        raise ValueError("infeasible Schur data")
    if abs(c) == 1:
        if any(y != c for y in values.values()):
            raise ValueError("boundary data force a constant")
        return None
    rest = {}
    for w, y in values.items():
        if w != node:
            if abs(y) > 1:
                raise ValueError("infeasible Schur data")
            z = factor(y, c)/factor(w, node)
            if abs(z) > 1:
                raise ValueError("data violate a Schur step")
            rest[w] = z
    return rest


def disk_interval(values, w):
    """Sharp P(w) interval for exact real values at distinct disk nodes."""
    steps = []
    ends = [F(-1), F(1)]
    while values:
        node = next(iter(values))
        c = values[node]
        values = reduce_data(values, node)
        if values is None:
            ends = [c, c]
            break
        steps.append((c, factor(w, node)))
    for c, b in reversed(steps):
        ends = [(c+b*y)/(1+c*b*y) for y in ends]
    return tuple(sorted(ends))


def predict(readings, t0, fraction, degree):
    """Return the full conditional interval for h, checking all supplied data."""
    _, _, _, w0 = params(t0, fraction, degree)
    interval = disk_interval(disk_data(readings, fraction, degree), w0)
    return tuple(sorted(response(t0, fraction, degree, y) for y in interval))


def anchored_share(readings, t0, fraction, degree):
    """Sharp x h'(x)/h(x) interval if h at the target contrast is known."""
    t, s, p, w = params(t0, fraction, degree)
    values = disk_data(readings, fraction, degree)
    if not t:
        disk_interval(values, F(0))
        return F(fraction), F(fraction)
    if w not in values:
        raise ValueError("the target value must be supplied")
    c = values[w]
    rest = reduce_data(values, w)
    qends = (F(0), F(0)) if rest is None else disk_interval(rest, w)
    q = (p+w*c)/(1+p*w*c)
    g = t*q
    out = []
    for z in qends:
        slope = (1-c*c)*z/(1-w*w)
        dgdt = q+degree*w*(1-p*p)*(c+w*slope)/(1+p*w*c)**2
        out.append(F(1,2)-(1-t*t)*dgdt/(2*(1-g*g)))
    return tuple(sorted(out))


def budget(nodes, t0, fraction, degree):
    """Worst absolute radius in h, independently of the measured values."""
    _, _, _, w = params(t0, fraction, degree)
    ws = {params(t, fraction, degree)[3] for t in nodes}-{F(0)}
    low, high = predict([], t0, fraction, degree)
    return (high-low)/2*prod(abs(factor(w, r)) for r in ws)
