"""Sharp common response and power-share envelopes from conductivity intervals.

Python 3.10+. Inputs are (t, lower, upper) with t=(1-sqrt(x))/(1+sqrt(x)).
For the directional case supply -1 < t < 1. The isotropic case folds
reciprocal readings to 0 <= t < 1. Supply rational numbers, not binary floats.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"two-phase-exact-contrast-queries"))
from contrast import disk_data, factor, params, reduce_data  # noqa: E402


def intersect(rows, fraction, degree):
    bounds = {}
    for t, a, b in rows:
        t, a, b = F(t), F(a), F(b)
        params(t, fraction, degree)
        if a <= 0 or a > b:
            raise ValueError("expected positive ordered conductivity bounds")
        if not t:
            if not a <= 1 <= b:
                raise ValueError("unit contrast must admit one")
            continue
        if t < 0 and degree == 2:
            t, a, b = -t, 1/b, 1/a
        if t in bounds:
            c, d = bounds[t]
            a, b = max(a,c), min(b,d)
        if a > b:
            raise ValueError("conflicting repeated or reciprocal data")
        bounds[t] = (a,b)
    return [(t, *bounds[t]) for t in sorted(bounds)]


@dataclass(frozen=True)
class Curve:
    fraction: F
    degree: int
    contacts: tuple
    steps: tuple
    tail: F

    @classmethod
    def at_limits(cls, contacts, fraction, degree, side):
        values = disk_data(contacts, fraction, degree)
        steps = []
        tail = F(side)
        while values:
            r = next(iter(values))
            c = values[r]
            values = reduce_data(values, r)
            if values is None:
                tail = c
                break
            steps.append((r, c))
        return cls(F(fraction), degree, tuple(contacts), tuple(steps), tail)

    def evaluate(self, t):
        """Return h and x h'/h exactly on a chosen rational t."""
        t, s, p, w = params(t, self.fraction, self.degree)
        dt = -(1-t*t)/4
        dw = self.degree*t**(self.degree-1)*dt
        y, dy = self.tail, F(0)
        for node, c in reversed(self.steps):
            b = factor(w, node)
            db = (1-node*node)*dw/(1-w*node)**2
            z, dz = b*y, db*y+b*dy
            y, dy = (c+z)/(1+c*z), (1-c*c)*dz/(1+c*z)**2
        q = (p+w*y)/(1+p*w*y)
        dq = (1-p*p)*(dw*y+w*dy)/(1+p*w*y)**2
        g = t*q
        dg = dt*q+t*dq
        h = s*(1+g)/(1-g)
        return h, F(1,2)+2*dg/(1-g*g)


def envelopes(rows, fraction, degree):
    """Return (least h / greatest share curve, greatest h / least share curve).

    Works simultaneously for all t above zero and every input t after folding.
    Worst-case work is exponential in the number of distinct readings.
    """
    params(0, fraction, degree)
    bounds = intersect(rows, fraction, degree)
    test = (1+max([F(0)]+[t for t, a, b in bounds]))/2
    best = {}
    # Order the selected contacts from strongest to weakest.
    for k in range(len(bounds)+1):
        for subset in combinations(reversed(bounds), k):
            for side in (-1, 1):
                contacts = [(t, a if side*(-1)**j < 0 else b)
                            for j, (t,a,b) in enumerate(subset)]
                try:
                    curve = Curve.at_limits(contacts, fraction, degree, side)
                except ValueError:
                    continue
                if not all(a <= curve.evaluate(t)[0] <= b for t,a,b in bounds):
                    continue
                score = side*curve.evaluate(test)[0]
                if side not in best or score > best[side][0]:
                    best[side] = (score, curve)
    if len(best) != 2:
        raise ValueError("infeasible interval data at this phase fraction")
    return best[-1][1], best[1][1]
