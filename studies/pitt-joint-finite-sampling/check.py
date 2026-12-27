"""Exact algebra checks for the controlled PITT moment transfer."""
from fractions import Fraction as F
from math import factorial, comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def kernel(n):
    """Maclaurin coefficients of G from its Riccati equation."""
    g = [F(1)]
    for j in range(1, n + 1):
        g.append((F(j == 1, 3) - 3 * sum(g[i] * g[j - i] for i in range(1, j)))
                 / (2 * j + 3))
    return g


def multiply(p, q, degree):
    z = [F(0)] * (degree + 1)
    for i, v in enumerate(p):
        for j, u in enumerate(q[:degree + 1 - i]):
            z[i + j] += v * u
    return z


def coefficients(m, j):
    return series_power(kernel(j), m - 1, j)[j]


def series_power(g, power, top):
    vals = [F(1)]
    for j in range(1, top + 1):
        vals.append(sum(((power + 1) * k - j) * g[k] * vals[j-k]
                        for k in range(1, j+1)) / j)
    return vals


def check_kernel():
    n = 48
    g = kernel(n)
    # Independent expression from z*sinh(sqrt z)/(3*(sqrt z*cosh(sqrt z)-sinh(sqrt z))).
    top = [F(1, factorial(2 * j + 1)) for j in range(n+1)]
    bottom = [F(6 * (j + 1), factorial(2 * j + 3)) for j in range(n+1)]
    assert multiply(g, bottom, n) == top
    assert g[1:3] == [F(1, 15), -F(1, 525)]
    assert all(abs(g[j]) <= F(1, 525 * 18 ** (j-2)) for j in range(2, n+1))
    # Base and slope of the affine inequality used in induction, for every j >= 3.
    assert 6 * F(18, 15) < 9 and 3 * F(18**2, 525) < 2
    r = F(30, 7 * 18)
    ratio = F(8, 7) * F(30, 7 * 35) * (2-r) / (1-r)**2
    assert ratio < F(1, 2)
    print(f"Riccati and hyperbolic series agree to degree {n}; tail ratio <= {ratio}")
    n = 24
    p = [F(1)] + [F(0)] * n
    for m in range(1, 8*n+1):
        if m > 1:
            p = multiply(p, g, n)
        vals = series_power(g, m - 1, n)
        assert vals == p
        for j in range(1, m // 8 + 1):
            assert vals[j] >= F(m - j, 30 * j) * vals[j-1] > 0
    print("two power-series recurrences agree for 1 <= m <= 192, 0 <= j <= 24")


def lagrange(nodes, index):
    """Polynomial taking 1 at the indexed node and 0 at the others."""
    basis = [F(1)]
    for k, y in enumerate(nodes):
        if k != index:
            gap = nodes[index] - y
            basis = multiply(basis, [-y / gap, F(1) / gap], len(basis))
    return basis


def check_moments():
    # Two distributions on (U,Z), with identical marginals and opposite association.
    laws = [[(F(1), F(2), F(1, 2)), (F(2), F(3), F(1, 2))],
            [(F(1), F(3), F(1, 2)), (F(2), F(2), F(1, 2))]]
    def moment(law, i, j):
        return sum(p * u**i * z**j for u, z, p in law)
    for m in (8, 12, 16):
        t = list(map(F, range(2*m, 3*m+1)))
        basis = [lagrange(t, i) for i in range(m+1)]
        recovered = []
        for law in laws:
            poly = [F(0)] * (m+1)
            for j, gamma in enumerate(series_power(kernel(m), m-1, m)):
                poly[m-j] = ((-1)**m * moment(law, m-j, j)
                             * gamma / factorial(m-j))
            values = [sum(u * x**k for k, u in enumerate(poly)) for x in t]
            for j in range(m//8 + 1):
                c = sum(L[m-j] * v for L, v in zip(basis, values))
                estimate = c * factorial(m-j) * (-1)**m / coefficients(m, j)
                assert estimate == moment(law, m-j, j)
                if j == 1:
                    recovered.append(estimate)
        assert recovered[0] - recovered[1] == F(2**(m-1) - 1, 2)
        print(f"m={m} polynomial-part replay, mixed moment gap {recovered[0]-recovered[1]}")
    # m=1 has no z dependence. Its missing moment cannot be obtained by division.
    assert coefficients(1, 1) == 0


def check_adaptive_adversary():
    # Test the cube argument on an explicit exact history observing three
    # independent affine summaries of a four-by-four cloud.
    points = [(i, j) for i in range(4) for j in range(4)]
    signs = [(-1)**(i+j) for i, j in points]
    for f in [lambda i, j: 1, lambda i, j: i, lambda i, j: j, lambda i, j: i*i + j*j]:
        assert sum(x * f(*p) for x, p in zip(signs, points)) == 0
    assert sum(abs(z) for z in signs) == 16
    print("16-node balanced example matches mass and three linear summaries")


if __name__ == "__main__":
    check_kernel()
    check_moments()
    check_adaptive_adversary()
