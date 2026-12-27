"""Exact-arithmetic checks for separator prediction, using thickness (not its square)."""
from fractions import Fraction as F
from math import prod, isqrt


def kernel(x, y):
    x, y = F(x), F(y)
    return x*x/(x*x+y*y)


def product(x, nodes):
    return prod((x-z)/(x+z) for z in nodes)


def predictor(target, nodes):
    """Return constant and coefficients for distinct positive ratios as Fractions."""
    a = F(target)
    xs = list(map(F, nodes))
    if a <= 0 or any(z <= 0 for z in xs) or len(set(xs)) < len(xs):
        raise ValueError("Use positive ratios, dropping repeated readings.")
    if a in xs:
        return F(0), [F(z == a) for z in xs]
    d = product(a, xs)
    return d/2 if xs else F(1, 2), [-d/product(x, [a] + xs[:i] + xs[i+1:])
                                     for i, x in enumerate(xs)]


def profile(x, a, nodes, sign):
    """Extreme response at thickness x for the common path z/(z+a)."""
    x, a = F(x), F(a)
    v = sign * product(x, list(map(F, nodes)))
    return x*(1+v)/(x*(1+v) + a*(1-v))


def circle_real(y, nodes):
    c, s = F(1), F(0)
    for u in nodes:
        # Real and imaginary parts of (y-iu)/(y+iu).
        h = y*y+u*u
        a, b = (y*y-u*u)/h, -2*y*u/h
        c, s = c*a - s*b, c*b + s*a
    assert c*c + s*s == 1
    return c


def check_prediction():
    for n in range(1, 13):
        a = F(1, 7)
        nodes = [F(1, 4) + F(3*k, 4*n) for k in range(1, n+1)]
        d = product(a, nodes)
        c, weights = predictor(a, nodes)
        for y in [F(0), F(1, 17), F(1, 2), F(5, 4), F(8)]:
            approx = c + sum(w*kernel(x,y) for x,w in zip(nodes, weights))
            assert approx - kernel(a,y) == d * circle_real(y, nodes+[a])/2
        for x in nodes:
            assert profile(x,a,nodes,1) == profile(x,a,nodes,-1) == x/(x+a)
        gap = profile(a,a,nodes,1) - profile(a,a,nodes,-1)
        assert gap == d
        assert c + sum(w*x/(x+a) for x,w in zip(nodes,weights)) == F(1, 2)
    assert predictor(1, [1, 2]) == (0, [1,0])
    print("residual identity, common transcript and signed target gap for n=1..12")


def weights3(y):
    # Solve three equations including normalization by two-by-two elimination.
    v = [[kernel(x,t) for t in y] for x in [F(1,2), F(1)]]
    (a,b,c),(d,e,f) = v
    A, B = F(2,3)-c, F(4,5)-f
    det = (a-c)*(e-f)-(b-c)*(d-f)
    w0 = (A*(e-f)-B*(b-c))/det
    w1 = ((a-c)*B-(d-f)*A)/det
    weights = [w0,w1,1-w0-w1]
    assert all(w > 0 for w in weights)
    return weights


def finite_tilts(precision):
    """Two populations of three rational positive tilts. No endpoint atoms."""
    def pair(p):
        lo = isqrt(p.numerator * precision**2 // p.denominator)
        return [F(lo, precision), F(lo+1, precision)]
    plus = [F(1,precision**2)] + pair(F(7,8))
    minus = pair(F(1,14)) + [F(precision**2)]
    def response(y):
        weights = weights3(y)
        assert sum(weights) == 1 and min(y) > 0
        def read(x):
            return sum(w*kernel(x,t) for w,t in zip(weights,y))
        assert read(F(1,2)) == F(2,3) and read(1) == F(4,5)
        return read(F(1,4))
    return response(plus) - response(minus)


def check_finite():
    for x in [F(1,4), F(1,2), F(13,16), F(1)]:
        f = profile(x,F(1,4),[F(1,2),F(1)],1)
        g = profile(x,F(1,4),[F(1,2),F(1)],-1)
        assert f == F(4,7)+F(3,7)*x*x/(x*x+F(7,8))
        assert g == F(6,7)*x*x/(x*x+F(1,14))
    gap = finite_tilts(10**5)
    assert F("0.199999999") < gap < F(1,5)
    print("rational positive tilts, readings 2/3 and 4/5 exactly, 0.199999999 < gap < 1/5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_prediction()
    check_finite()
