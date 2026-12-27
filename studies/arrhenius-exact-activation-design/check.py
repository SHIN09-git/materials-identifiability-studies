"""Rational tests for the exact share solver and the interior optimal design."""
from fractions import Fraction as F
from itertools import permutations
from math import prod

from share import factor, share_boxes, upper_box
from contrast import anchored_share, response

if not __debug__:
    raise RuntimeError("Enable assertions to replay the certificates.")


def check_overlap(box, other):
    assert max(box[0], other[0]) <= min(box[1], other[1])


def reference(nodes):
    return [(t, (1-t)/(1+t)) for t in nodes]


def radius(nodes, target, degree):
    """Direct rational form with the extremal derivative of the residual Schur function."""
    w = target**degree
    ws = {t**degree for t in nodes if t}
    assert w not in ws
    dw = -degree*target**(degree-1)*(1-target**2)/4
    A = target**(degree+1)*prod(factor(w, r) for r in ws)
    dlog = -(degree+1)*(1-target**2)/(4*target)
    dlog += sum(dw*(1-r*r)/((w-r)*(1-w*r)) for r in ws)
    a, b = abs(A*dlog), abs(A*dw)/(1-w*w)
    return upper_box([([2*b, 2*a, -2*b], [1, 0, -A*A])], 1, 90)


def check_reference():
    for d in (1, 2):
        for t0 in (F(1,3), F(3,4), -F(3,4)):
            for nodes in ([], [F(1,2)], [F(1,4), F(5,9)], [F(2,5), F(4,5)]):
                lo, hi = share_boxes(reference(nodes), t0, F(1,2), d, 90)
                box = radius(nodes, t0, d)
                check_overlap((F(1,2)-lo[1], F(1,2)-lo[0]), box)
                check_overlap((hi[0]-F(1,2), hi[1]-F(1,2)), box)
        nodes = [F(1,3), F(1,2), F(2,3)]
        lo, hi = share_boxes(reference(nodes), F(3,4), F(1,2), d, 90)
        print(f"half fraction, degree {d}, x0=1/49, three exact reads: "
              f"unanchored share [{float(lo[0]):.12f}, {float(hi[1]):.12f}]")


def check_data():
    for d in (1, 2):
        for f in (F(1,2), F(9,10), F(1,20)):
            for c in (F(-1), F(-1,4), F(0), F(1,3), F(1)):
                data = [(t, response(t, f, d, c)) for t in (F(1,3), -F(1,4), F(1,2))]
                for box, value in zip(share_boxes(data, F(1,2), f, d),
                                      anchored_share(data, F(1,2), f, d), strict=True):
                    assert box[0] <= value <= box[1]
                for box in share_boxes(data, 0, f, d):
                    assert box[0] <= f <= box[1]
            try:
                share_boxes([(F(1,2),1)], F(1,3), f, d)
                raise AssertionError("expected infeasibility")
            except ValueError:
                pass

    data = [(F(1,3),F(65,96)), (F(1,2),F(193,345)), (F(2,3),F(81,185))]
    lo, hi = share_boxes(data, F(3,4), F(1,3), 1, 90)
    for order in permutations(data):
        assert (lo, hi) == share_boxes(order, F(3,4), F(1,3), 1, 90)
    print(f"asymmetric directional data, x0=1/49, min {float(lo[0]):.12f}, "
          f"max {float(hi[1]):.12f}")


def interior_example():
    # t0=1/3, d=1, n=2. q is the common limiting pseudohyperbolic distance.
    H = lambda q: 1/q-q-F(8,3)
    A = lambda q: q*q/9
    eq = lambda q: H(q)-q*(1-A(q)**2)/(1+A(q)**2*q*q)
    convert = lambda q: (1+3*q)/(3+q)
    x = lambda q: ((1-convert(q))/(1+convert(q)))**2

    left, right = F(13,49), F(7,11)
    assert (convert(left), convert(right)) == (F(11,20), F(4,5))
    assert eq(left) > 0 > eq(right)
    assert 0 < H(left) < (1-A(left)**2)/(1+A(left)**2)
    lo, hi = F("0.305161452696028674916105007698"), F("0.305161452696028674916105007699")
    assert left < lo < hi < right and eq(lo) > 0 > eq(hi) and H(hi) > 0
    lower = A(lo)*(1+H(hi)*lo)/2
    upper = A(hi)*(1+H(lo)*hi)/2
    assert F("0.00565524921400729") < lower < upper < F("0.00565524921400730")
    assert F("0.07085644165706903") < x(hi) < x(lo) < F("0.07085644165706904")
    # Limiting near-end cluster, optimizing over the free Schur value.
    a, h = A(left), H(left)
    near = upper_box([([a/2, a*h, -a/2], [1, 0, -a*a])], 1, 90)
    assert F("0.00665189235844239") < near[0] < near[1] < F("0.00665189235844240")
    assert upper < F(86,100)*near[0]

    # A pair of distinct rational probes within 1e-14 of the optimal limiting error.
    nodes = [F("0.57954335"), F("0.57954336")]
    proposed = radius(nodes, F(1,3), 1)
    assert proposed[1] < lower+F(1,10**14) and proposed[0] > upper
    brackets = share_boxes(reference(nodes), F(1,3), F(1,2), 1, 90)
    check_overlap((brackets[1][0]-F(1,2), brackets[1][1]-F(1,2)), proposed)
    print("weak target x0=1/4, two directional probes")
    print("optimal cluster x in (0.07085644165706903, 0.07085644165706904)")
    print("infimal radius in (0.00565524921400729, 0.00565524921400730)")
    print("nearest endpoint cluster in (0.00665189235844239, 0.00665189235844240)")
    print("distinct rational probes within 1e-14, improvement over nearest endpoint > 14%")


if __name__ == "__main__":
    check_reference()
    check_data()
    interior_example()
