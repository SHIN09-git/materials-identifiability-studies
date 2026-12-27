"""Enclose the best exact fixed-design width on [1/4,1] by rational alternation."""
from fractions import Fraction as F
from math import prod

from check import product

DESIGNS = [
    "0.5",
    "0.309016994374947424 0.809016994374947424",
    "0.27585603311918077 0.5 0.906269829132176552",
    "0.264467756083883703 0.386603898591014664 0.646656696714983483 0.945294820441948963",
    "0.259236493521043155 0.335892170231631911 0.5 0.744286476900010874 0.964370396329661046",
    "0.256405554392413227 0.309016994374947424 0.420366959916734272 0.594718481322889027 "
    "0.809016994374947424 0.975017879750725268",
    "0.253598251916016531 0.282826754207309292 0.343463600346852133 0.438769238454431389 "
    "0.569775586093107305 0.727879168993551449 0.883933348882377666 0.985811211675038855",
]


def bound(nodes):
    assert F(1, 4) < min(nodes) and max(nodes) < 1
    peaks = [F(1,4)]
    bounds = [abs(product(F(1,4), nodes)), abs(product(F(1), nodes))]
    for left, right in zip(nodes, nodes[1:]):
        assert left < right
        l, r = left, right
        for _ in range(72):
            x = (l+r)/2
            if sum(y/(x*x-y*y) for y in nodes) > 0:
                l = x
            else:
                r = x
        peaks.append((l+r)/2)
        bounds.append(prod(max(abs((t-y)/(t+y)) for t in (l,r)) for y in nodes))
    values = [product(t, nodes) for t in peaks + [F(1)]]
    assert all(x*y < 0 for x,y in zip(values,values[1:]))
    return min(map(abs, values)), max(bounds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for line in DESIGNS:
        nodes = list(map(F, line.split()))
        lo, hi = bound(nodes)
        scale = 10**17
        l, r = lo*scale//1, -((-hi*scale)//1)
        assert 0 < l <= r and r-l < 20
        print(f"{len(nodes)} readings: [{l}, {r}] x 10^-17")
