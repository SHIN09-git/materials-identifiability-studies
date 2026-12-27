"""Exact envelope checks on interval data, including mixed contrast signs."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import sys

from envelopes import envelopes
from contrast import predict, response
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"arrhenius-exact-activation-design"))
from share import share_boxes  # noqa: E402

if not __debug__:
    raise RuntimeError("Enable assertions to replay these tests.")


def infeasible(rows, degree=1):
    try:
        envelopes(rows, F(1,2), degree)
    except ValueError:
        return
    raise AssertionError("expected infeasible data")


def example():
    pts = [F(1,7), F(1,5), F(1,4), F(1,3), F(1,2), F(2,3)]
    rows = [(t, (1-t)/(1+t)*F(999,1000), (1-t)/(1+t)*F(1001,1000)) for t in pts]
    for d in (1,2):
        curves = envelopes(rows, F(1,2), d)
        active = [F(2,3), F(1,2), F(1,3)] + ([F(1,7)] if d == 1 else [])
        print(f"degree {d}, effective t nodes:", *active)
        assert all([t for t,h in k.contacts] == active for k in curves)
        sub = envelopes([r for r in rows if r[0] in active], F(1,2), d)
        assert sub == curves
        for c in curves:
            assert all(a <= c.evaluate(t)[0] <= b for t,a,b in rows)
            assert c.evaluate(F(0)) == (1,F(1,2))
        for t in (F(3,4), F(4,5)):
            low, high = [c.evaluate(t) for c in curves]
            assert low[0] < high[0] and low[1] > high[1]
            print(f"  x={((1-t)/(1+t))**2}, "
                  f"h=[{float(low[0]):.10f}, {float(high[0]):.10f}] "
                  f"share=[{float(high[1]):.10f}, {float(low[1]):.10f}]")


def regression():
    rng = Random(1983)
    total = 0
    for d in (1,2):
        for j in range(10):
            f = F(rng.randint(1,9),10)
            a, b = F(rng.randint(-9,9),10), F(rng.randint(-9,9),10)
            if j == 0:
                a = F(1)  # saturated Schur case
            def h(t):
                return response(t, f, d, (a+b*t**d)/(1+a*b*t**d))

            ts = [F(k, 11) for k in rng.sample([1,2,3,4,5,6], 3)]
            if d == 1:
                ts = [-t if rng.choice([True, False]) else t for t in ts]
                if j in (1, 2):
                    ts = [-abs(t) for t in ts]
            exact = [(t,h(t)) for t in ts]
            boxes = [(t,z,z) for t,z in exact]
            curves = envelopes(boxes, f, d)
            widened = [(t,z*F(rng.randint(980,1000),1000),z*F(rng.randint(1000,1020),1000))
                       for t, z in exact]
            outer = envelopes(widened, f, d)
            for query in (F(2,3), F(4,5)):
                inner = [k.evaluate(query) for k in curves]
                wide = [k.evaluate(query) for k in outer]
                # Compare against independent fixed-reading Schur steps and quadratic optimizer.
                assert tuple(p[0] for p in inner) == predict(exact, query, f, d)
                share = share_boxes(exact, query, f, d, 65)
                assert all(a0 <= p[1] <= b0 for p,(a0,b0) in zip(inner[::-1],share,strict=True))
                assert wide[0][0] <= inner[0][0] <= h(query) <= inner[1][0] <= wide[1][0]
                assert wide[1][1] <= inner[1][1] <= inner[0][1] <= wide[0][1]
                total += 1
    print(f"exact and nested interval comparisons: {total}")


def boundary_cases():
    f = F(1,2)
    a, b = F(1,3), F(2,3)
    low, high = predict([], a, f, 1)
    higher = predict([], b, f, 1)[1]
    infeasible([(a, low, low), (b, higher, higher)])
    infeasible([(a, low, low), (a,high,high)])
    infeasible([(0, 2, 3)])
    infeasible([(a, F(1,2), F(1,2)), (-a, F(19,10), F(19,10))], 2)
    single = [(a, F(1,2), F(1,2))]
    folded = single + [(-a, F(19,10), F(21,10)), (0,F(1,2),2)]
    assert envelopes(single, f, 2) == envelopes(folded, f, 2)
    for d in (1,2):
        low, high = envelopes([], f, d)
        assert (low.evaluate(b)[0],high.evaluate(b)[0]) == predict([], b, f, d)
    print("inconsistent, reciprocal, redundant, saturated and empty inputs checked")


if __name__ == "__main__":
    example()
    regression()
    boundary_cases()
