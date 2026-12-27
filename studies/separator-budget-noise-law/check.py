"""Exact finite upper bounds on the number of reads matching a continuous band."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

ROOTS = {
    3: "0.52414893 0.70710678 0.95392735",
    4: "0.51360272 0.61995811 0.80650611 0.97351509",
    5: "0.50871100 0.57753486 0.70710678 0.86574861 0.98287633",
    6: "0.50605122 0.55408231 0.64696526 0.77283903 0.90239301 0.98804227",
}


def uniform_bound(roots, left, right, steps=50):
    """Each gap has a unique critical point. Bracket it by its log derivative."""
    assert 0 < left < roots[0] and roots[-1] < right
    assert all(x < y for x, y in zip(roots, roots[1:]))

    def enclosure(lo, hi):
        return prod(max(abs((s-x)/(s+x)) for x in (lo, hi)) for s in roots)

    vals = [enclosure(left, left), enclosure(right, right)]
    for lo, hi in zip(roots, roots[1:]):
        for _ in range(steps):
            x = (lo+hi)/2
            if sum(s/(x*x-s*s) for s in roots) > 0:
                lo = x
            else:
                hi = x
        vals.append(enclosure(lo, hi))
    return max(vals)


def determinant(matrix):
    if not matrix:
        return Q(1)
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j, x in enumerate(matrix[0]))


def small_checks():
    # Sanity checks only. General total positivity and analytic bounds are proved.
    ts = [Q(i, 9) for i in (1, 2, 6, 13)]
    rs = [Q(i, 4) for i in (1, 3, 5, 10, 14)]
    minors = 0
    for size in range(1, len(ts)+1):
        for rows in combinations(ts, size):
            for cols in combinations(rs, size):
                assert determinant([[(x+y)**-2 for y in cols] for x in rows]) > 0
                minors += 1
    # Check the Cayley difference formula for rational f, x and h.
    for x in ts:
        for h in rs:
            def s(f):
                return (h*f-x*(1-f))/(h*f+x*(1-f))
            for p, q in combinations([Q(i, 7) for i in range(8)], 2):
                slope = (s(q)-s(p))/(q-p)
                assert 2*min(h/x, x/h) <= slope <= 2*max(h/x, x/h)
    print(f"positive minors on example matrix: {minors}, Cayley slope checks passed")


def main():
    left, right = Q(1, 2), Q(1)
    for k, raw in ROOTS.items():
        roots = list(map(Q, raw.split()))
        assert k == len(roots)
        cap = Q(1, 10**k)
        bound = uniform_bound(roots, left, right)
        # N >= k+1 implies m_k >= 2 sqrt(l/u) eps, a contradiction.
        assert bound**2 < 4*left/right*cap**2
        ceiling = int(bound/cap*10**5)+1
        assert Q(ceiling, 10**5)**2 < 2
        print(f"eps=1e-{k}: m_{k}/eps < {ceiling}/100000 < sqrt(2), "
              f"so at most {k} readings are sufficient for exact optimality")
    small_checks()


if __name__ == "__main__":
    main()
