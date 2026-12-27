"""Convert both worst-case pairs to finite laminate recipes. Requires SymPy."""
import sympy as sp

from contrast import budget, predict
from fractions import Fraction as F


s, x = sp.symbols("s x")
t = (1-s)/(1+s)
nodes = [F(1, 3), F(1, 2), F(2, 3)]
target, fraction = F(3, 4), F(1, 3)


def rational_response(degree, sign):
    lo, hi = predict([], target, fraction, degree)
    a, b = sp.Rational(lo), sp.Rational(hi)
    p = sp.Rational(1-2*fraction)
    w = t**degree
    B = sp.prod((w-r**degree)/(1-w*r**degree) for r in map(sp.Rational, nodes))
    H = (a+b+sign*(b-a)*B)/2
    ti = sp.Rational(target)
    si = (1-ti)/(1+ti)
    q = (H-si)/(ti*(H+si))
    P = sp.cancel((q-p)/((1-p*q)*ti**degree))
    g = sp.cancel(t*(p+w*P)/(1+p*w*P))
    num, den = sp.cancel(s*(1+g)/(1-g)).as_numer_denom()

    def even(poly):
        terms = sp.Poly(poly, s).terms()
        assert all(i % 2 == 0 for (i,), c in terms)
        return sum(c*x**(i//2) for (i,), c in terms)

    return sp.cancel(even(num)/even(den))


def block_weights(h):
    """Return approximate (inner fraction, outer weight) after exact sign checks."""
    num, den = (sp.Poly(p, x, domain=sp.QQ) for p in h.as_numer_denom())
    assert sp.gcd(den, num).degree() == 0
    assert den.degree() <= num.degree() <= den.degree()+1
    pure0 = h.subs(x, 0)
    pure1 = sp.limit(h/x, x, sp.oo)
    assert pure0 >= 0 and pure1 >= 0
    out = [(0., float(pure0))] if pure0 else []
    boxes = den.intervals(eps=sp.Rational(1, 10**20))
    assert len(boxes) == den.degree()
    for (l, u), mult in boxes:
        assert mult == 1 and l <= u < 0
        if l < u:
            assert num.count_roots(l, u) == 0 and den.diff().count_roots(l, u) == 0
        r = -(l+u)/2
        # The residue sign is constant on this isolating box.
        residue = num.eval(-r)/den.diff().eval(-r)
        assert residue < 0
        out.append((float(r/(1+r)), float(-residue/(r*(1+r)))))
    if pure1:
        out.append((1., float(pure1)))
    return sorted(out)


def replay():
    for d in (1, 2):
        hs = [rational_response(d, sign) for sign in (-1, 1)]
        for j, h in enumerate(hs):
            assert h.subs(x, 1) == 1
            assert sp.diff(h, x).subs(x, 1) == sp.Rational(1,3)
            if d == 2:
                assert sp.cancel(h*h.subs(x, 1/x)) == 1
            blocks = block_weights(h)
            assert abs(sum(w for f, w in blocks)-1) < 1e-13
            assert abs(sum(f*w for f, w in blocks)-1/3) < 1e-13
            for z in (1/4, 1/9, 1/25, 1/49, .5, 2, 10):
                k = sum(w*z/(z+(1-z)*f) for f, w in blocks)
                assert abs(k-float(h.subs(x, z))) < 1e-12
            print("degree", d, "side", j, "h =", h)
            print("   approximate (phase fraction, weight)",
                  " ".join(f"({f:.9f},{w:.9f})" for f, w in blocks))
        gap = sp.factor(hs[1]-hs[0])
        assert all(gap.subs(x, sp.Rational(1, i)) == 0 for i in (4,9,25))
        assert gap.subs(x, sp.Rational(1,49)) == 2*sp.Rational(
            budget(nodes, target, fraction, d))
        print("exact gap =", gap)


if __name__ == "__main__":
    replay()
