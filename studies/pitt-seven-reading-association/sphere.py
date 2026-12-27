"""Interval evaluations of the spherical Robin deficit using python-flint."""
import math

from flint import arb, ctx

ctx.prec = 128
PI = arb.pi()


def root(beta, k):
    """Bracket alpha*cot(alpha)=1-beta inside (k*pi, (k+1)*pi)."""
    # Ordinary doubles only choose a seed. Every returned bracket has sign checks.
    u = 1.0 - float(beta)
    if k == 0:
        a, b = 0.0, math.pi
        for _ in range(54):
            m = (a + b) / 2
            if m / math.tan(m) > u:
                a = m
            else:
                b = m
        y = (a + b) / 2
    else:
        y = (k + 0.5) * math.pi
        for _ in range(6):
            y -= (y - k*math.pi - math.atan2(y, u)) / (1 - u/(u*u + y*y))
    z = arb(y)
    if k < 24:
        for _ in range(2):
            cot = 1/z.tan()
            z = (z - (z*cot - 1 + beta)/(cot - z*(1 + cot*cot))).mid()
        tol = arb("1e-26")
    else:
        tol = arb("1e-10")
    lo, hi = z - tol, z + tol
    assert k * PI < lo < hi < (k + 1)*PI
    assert lo/lo.tan() > 1 - beta > hi/hi.tan()
    return lo.union(hi)


def spectrum(x, v, q, modes):
    beta = 5*x/(q*v)
    assert beta > 0
    out = []
    for k in range(modes):
        a2 = root(beta, k)**2
        w = 6*beta**2 / (a2*(a2 + beta**2 - beta))
        assert w > 0
        out.append((w, a2/(15*x)))
    return out


def deficit(spec, t, count=None):
    """Truncated at count, with tail bounded separately in the calling code."""
    return sum(w * (-s*t).exp() for w, s in spec[:count])


def cutoff(t):
    """Uniform late-time tail smaller than exp(-45) for X <= 1.5."""
    m = math.ceil(math.sqrt(46*22.5/(math.pi**2*float(t))))
    assert (m*PI)**2 * t > 45 * arb("22.5")
    return m
