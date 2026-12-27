"""Rational tests, including optimal transcripts and degenerate observations."""
from fractions import Fraction as F
from itertools import permutations
from math import prod

from contrast import (anchored_share, budget, contrast, disk_interval, factor,
                      inverse, params, predict, response)

if not __debug__:
    raise RuntimeError("Enable assertions for this replay.")


def impossible(routine, *args):
    try:
        routine(*args)
    except ValueError:
        return
    raise AssertionError("expected infeasible data")


def maximizers(nodes, t0, f, degree):
    """One common report, with h-target endpoints symmetric in ordinary units."""
    lo, hi = predict([], t0, f, degree)
    center = (lo+hi)/2
    radius = (hi-lo)/2
    c = inverse(t0, f, degree, center)
    data = [(x, response(x, f, degree, c)) for x in nodes]
    D = budget(nodes, t0, f, degree)
    for order in permutations(data):
        assert predict(order, t0, f, degree) == (center-D, center+D)
    ws = {t**degree for t in nodes if t}
    for sign in (-1, 1):
        def h(t):
            B = prod(factor(t**degree, w) for w in ws)
            y = inverse(t0, f, degree, center+sign*radius*B)
            return response(t, f, degree, y)

        assert all(h(t) == y for t, y in data)
        assert abs(h(t0)-center) == D
        if degree == 2:
            assert h(-t0)*h(t0) == 1
    return D/radius, center, D, data


def anchor_tests(nodes, t0):
    for degree in (1, 2):
        f = F(1, 2)
        reference = [(t, (1-t)/(1+t)) for t in nodes+[t0]]
        lo, hi = anchored_share(reference, t0, f, degree)
        w = t0**degree
        D = prod(abs(factor(w, t**degree)) for t in nodes)
        beta = degree*t0**(degree-1)*(1-t0*t0)/(4*(1-w*w))
        radius = 2*t0**(1+degree)*beta*D
        assert (lo, hi) == (f-radius, f+radius)
        print(f"degree {degree}, half fraction, anchored share {lo} to {hi}")
    f = F(1,20)
    # Exact comparison to the directional one-reading formula.
    for t in (F(1,4), F(2,3), -F(2,3), -F(1,2)):
        x = contrast(t)
        for y in (F(-1), F(-1,3), F(0), F(1,2), F(1)):
            h = response(t, f, 1, y)
            a, b = sorted((F(1), x))
            mean, m = x+(1-x)*f, x/h
            low = 1/b+(b-m)**2/(b*m*(b-mean))
            high = 1/a-(m-a)**2/(a*m*(mean-a))
            expected = tuple(sorted((x*z-1)/(x-1) for z in (low, high)))
            assert anchored_share([(t,h)], t,f,1) == expected


def tests():
    nodes = [F(1,3), F(1,2), F(2,3)]
    t0, f = F(3,4), F(1,3)
    print("input contrasts", *map(contrast, nodes), "target", contrast(t0))
    for degree in (1, 2):
        ratio, center, D, data = maximizers(nodes, t0, f, degree)
        lo, hi = predict([], t0, f, degree)
        print(f"degree {degree}, fraction 1/3, no-data bounds {lo} to {hi}")
        print("radius ratio", ratio, "absolute radius", D, "reports", *[y for t, y in data])
        print("conditional interval", center-D, "to", center+D)
        assert predict(data+[(0,1)], 0, f, degree) == (1,1)
        assert predict(data, data[0][0], f, degree) == (data[0][1],)*2
        assert budget(nodes+[0, nodes[0]], t0, f, degree) == D
        if degree == 1:
            assert ratio == F(1,27)
            x = contrast(t0)
            assert (lo, hi) == (x/(x+(1-x)*f), 1-f+f*x)
        else:
            t, y = data[0]
            assert predict(data+[(-t,1/y)], t0, f, degree) == (center-D, center+D)
            impossible(predict, data+[(-t,y)], t0, f, degree)
        for target in (F(-3,4), F(1,5), F(-1,6)):
            for frac in (F(1,100), F(1,2), F(9,10)):
                maximizers(nodes, target, frac, degree)
        extreme = [(x, response(x, f, degree, 1)) for x in nodes]
        assert predict(extreme, t0, f, degree) == (response(t0, f, degree, 1),)*2
        impossible(predict, extreme[:1]+data[1:], t0, f, degree)
        impossible(predict, [(0,F(1,2))], t0, f, degree)
        impossible(anchored_share, data, t0, f, degree)
    impossible(disk_interval, {F(1,3):F(1,2), F(1,2):F(-1,2)}, t0)
    anchor_tests(nodes, t0)
    print("exact checks passed")


if __name__ == "__main__":
    tests()
