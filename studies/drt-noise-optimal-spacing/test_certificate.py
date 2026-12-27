"""Independent spot and failure tests for the arithmetic used by check.py."""
from fractions import Fraction as F
from itertools import product
from math import comb
import unittest

import check
from bernstein import X, Y, grid, halves, prove


def evaluate(table, x, y):
    def terms(u, n):
        return [comb(n, i) * u**i * (1 - u)**(n - i) for i in range(n + 1)]
    return sum(w * v * a for w, row in zip(terms(x, len(table) - 1), table)
               for v, a in zip(terms(y, len(row) - 1), row))


class Verify(unittest.TestCase):
    def test_polynomial_and_split(self):
        p = X**3 - 5 * X * Y**4 + 3 * X * Y - 1
        table = grid(p, (2, 4, 0, 1))
        scale = F(table[0][0], 7)
        self.assertGreater(scale, 0)
        children = list(zip(*(halves(r) for r in table)))
        for x, y in product([F(0), F(1, 5), F(2, 3), F(1)], repeat=2):
            u = 2 + 2 * x
            self.assertEqual(evaluate(table, x, y), scale * (u**3 - 5 * u * y**4 + 3 * u * y - 1))
            for k in range(2):
                self.assertEqual(evaluate(children[k], x, y), 16 * scale * p(u, (y + k) / 2))

    def test_hidden_negative_interval(self):
        p = (3 * X - 1)**2 - F(1, 10**8)
        with self.assertRaises(AssertionError):
            prove([[p]], (0, 1, 0, 1), univariate=True)

    def test_noise_witness_directly(self):
        # Evaluate all moments against the original rational kernels.
        w1, w2 = F("1.5562"), F("2.1234")
        for st in range(2):
            nodes = check.NODES[st:st + 6]
            data = check.row(nodes, (-1)**(st + 1))
            U, _ = check.dual(data, check.D)
            q = [prod_factors(t, w1, w2) for t in nodes]
            weights = [t * p(w1 + w2, w2 - w1) for t, p in zip(q, U)]
            nu = [s * u / sum(weights) for s, u in zip(data[2], weights)]
            self.assertEqual(sum(nu), 0)
            self.assertEqual(sum(map(abs, nu)), 1)
            for w, sign in ((w1, 1), (w2, -1)):
                r = sum(v / (1 + (w * t)**2) for t, v in zip(nodes, nu) if t is not None)
                j = sum(v * w * t / (1 + (w * t)**2) for t, v in zip(nodes, nu) if t is not None)
                self.assertEqual((r, j), (sign * check.ETA, -sign * check.ETA))


def prod_factors(t, x, y):
    if t is None:
        return (x * y)**2
    return (1 + (x * t)**2) * (1 + (y * t)**2)


if __name__ == "__main__":
    unittest.main()
