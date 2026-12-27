"""Finite-noise global design certificate. All verification uses exact rationals."""
from fractions import Fraction as F
from math import prod

from bernstein import X, Y, Poly, prove

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O.")

ETA = F(1, 10000)
LOW = F("0.08420162576490")
HIGH = F("0.08420162576491")
NODES = [0, F("0.10558399908621165511"), F("0.33414386121590783674"),
         F(1, 2), 2, 1 / F("0.23928685302749059741"), None]
L, D = X, Y                # sum and positive difference of the two frequencies
S = (L * L - D * D) * F(1, 4)
B = 2 * S + D * D


def inverse(matrix):
    n = len(matrix)
    a = [list(map(F, row)) + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[j], a[k] = a[k], a[j]
        pivot = [v / a[j][j] for v in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [v - a[i][j] * w for v, w in zip(a[i], pivot)]
        a[j] = pivot
    return [row[n:] for row in a]


def row(nodes, start_sign):
    assert len(nodes) == 6
    signs = [start_sign * (-1) ** i for i in range(6)]
    g = [1 if t is not None and t <= F(1, 2) else -1 for t in nodes]
    assert all(t is None or 0 <= t <= F(1, 2) or t >= 2 for t in nodes)
    lam = [F(1) / abs(prod(t - u for u in nodes if u != t and u is not None))
           if t is not None else F(1) for t in nodes]
    basis = [[F(t) ** j for j in range(5)] if t is not None else [0, 0, 0, 0, 1]
             for t in nodes]
    for col in zip(*basis):
        assert sum(a * b * c for a, b, c in zip(lam, signs, col)) == 0
    return basis, lam, signs, g


def pure_coeffs(data):
    basis, lam, signs, g = data
    return [sum(u * (z * v - LOW) * r[k] for u, z, v, r in zip(lam, signs, g, basis))
            for k in (0, 2, 4)]


def restrict(rows):
    center = row([0, F(1, 4), F(1, 2), 2, 4, None], 1)
    A, B0, C = pure_coeffs(center)
    assert B0 > 0 > C and min(A + 2 * B0 * s + C * s**2 for s in (1, 2)) > 0
    A, B0, C = pure_coeffs(rows[0])
    assert B0 > 0 and C > 0 and A + 7 * B0 + C * F(49, 4) > 0
    A, B0, C = pure_coeffs(rows[1])
    assert B0 > 0 > C
    assert min(A + B0 * (2 * s + F(36, 25)) + C * s**2 for s in (2, F(7, 2))) > 0
    assert F(14, 5)**2 < 8 and 14 + F(36, 25) < 16
    print("noiseless exclusions leave 14/5 < L < 4 and 0 < d < 6/5")


def dual(data, cutoff):
    basis, lam, signs, g = data
    q = [r[0] + B * r[2] + S * S * r[4] for r in basis]
    norm = sum(t * u for t, u in zip(q, lam))
    # T(P) = d L s^2 (alpha_1 - alpha_2 - beta_1 + beta_2).
    T = [-B * S * S, L * S * S, 2 * S * S, -L * S, -B]
    coefficients = list(zip(*inverse(basis[:5]))) + [[0] * 5]
    r = [sum(u * v for u, v in zip(c, T)) for c in coefficients]
    for col, target in zip(zip(*basis), T):
        assert sum(v * w for v, w in zip(r, col)) == target
    H = sum(t * u * z for t, u, z in zip(q, r, signs))
    den = cutoff * L * S * S
    U = [w * den + ETA * (z * y * norm - w * H) for w, z, y in zip(lam, signs, r)]
    assert sum(t * u for t, u in zip(q, U)) == den * norm
    for col, target in zip(zip(*basis), T):
        assert sum(t * z * u for t, z, u in zip(col, signs, U)) == ETA * norm * target
    test = sum(t * u * (z * v - LOW) for t, u, z, v in zip(q, U, signs, g))
    return U, test


def lower():
    rows = row(NODES[:6], -1), row(NODES[1:], 1)
    restrict(rows)
    # Verify the signs of the four moments directly on the five forward basis functions.
    w1, w2 = (L - D) * F(1, 2), (L + D) * F(1, 2)
    T = [-B * S * S, L * S * S, 2 * S * S, -L * S, -B]
    assert T[0] + B * T[2] + S * S * T[4] == 0
    for w, other, sign in [(w1, w2, 1), (w2, w1, -1)]:
        assert T[0] + other**2 * T[2] == sign * D * L * S**2
        assert w * (T[1] + other**2 * T[3]) == -sign * D * L * S**2
    for lo, hi, cutoff in [(0, F(1, 10), F(1, 10)), (F(1, 10), F(6, 5), D)]:
        rect = F(14, 5), 4, lo, hi
        (U, f), (V, h) = (dual(r, cutoff) for r in rows)
        weights = prove([U + V], rect)
        mix = F("0.25890105") + (L - F("3.67963796")) * F(1, 2)
        bound = prove([[f], [h], [mix, mix * f + h]], rect)
        print(f"d in [{lo}, {hi}] (leaves, max depth) weights {weights}, bounds {bound}")
    print("global lower bound > 0.08420162576490 for every pair")


def upper():
    w1, w2 = F("1.55620918111973314069"), F("2.12342877721253692636")
    const, a1, a2, b1, b2 = map(F, """
    -0.91834520477690669868
    12.63965192228343315750 -10.63965192228343315750
    -2.16229664047468735308 0.02670493309351273179
    """.split())
    margin = HIGH - ETA * (abs(a1) + abs(a2) + abs(b1) + abs(b2))
    for sign in (1, -1):
        k, v = (Poly(1), X) if sign == 1 else (X, Poly(1))
        D1, D2 = k**2 + w1**2 * v**2, k**2 + w2**2 * v**2
        Q = D1 * D2
        P = (const * Q + (a1 * k**2 + b1 * k * w1 * v) * D2
             + (a2 * k**2 + b2 * k * w2 * v) * D1)
        residual = sign * Q - P
        result = prove([[margin * Q + residual, margin * Q - residual]],
                       (0, F(1, 2), 0, 1), univariate=True)
        print(f"band {sign:+d} upper check (leaves, max depth) {result}")
    print("candidate upper bound < 0.08420162576491 including noise")


if __name__ == "__main__":
    upper()
    lower()
