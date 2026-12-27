"""Box certificate for a tensor Chebyshev interpolant in two real variables."""
from functools import lru_cache

from flint import arb, arb_mat
from sphere import PI


def nodes(n):
    return [((arb(2*j+1)/(2*n)).cos_pi()) for j in range(n)]


def transform(n):
    return arb_mat([[(1 if k == 0 else 2) * (arb(k*(2*j+1))/(2*n)).cos_pi()/n
                     for j in range(n)] for k in range(n)])


def enclose(values, rho, size, node_error, limit):
    n = len(values)
    assert n >= 2 and all(len(row) == n for row in values)
    # Each angle is in [0, pi]. The nodes are roots, in decreasing cosine order.
    T = transform(n)
    C = T * arb_mat(values) * T.transpose()
    # Sum of two one-variable interpolation errors, and error from modal omissions.
    leb = arb(2*n-1).sqrt()
    error = ((1+leb)**2 * 2 * size * rho**(1-n)/(rho-1) + leb**2*node_error)
    assert 0 < error < limit
    hessian = sum((i*i+j*j) * abs(C[i,j]) for i in range(n) for j in range(n))
    # Indexed by integers on a common dyadic grid. Adaptive subdivision is exact.
    level = 26
    width = 1 << level

    @lru_cache(None)
    def row(i):
        return arb_mat([[(arb(k*i)/width).cos_pi() for k in range(n)]])

    @lru_cache(None)
    def product(i):
        return row(i) * C

    @lru_cache(None)
    def value(i, j):
        return (product(i)*row(j).transpose())[0,0].abs_upper()

    maxdepth, leaves = 0, 0
    todo = [(0, 0, width)]
    while todo:
        x, y, h = todo.pop()
        v = max(value(i,j) for i in (x,x+h) for j in (y,y+h))
        if v + hessian * (PI*h/width)**2 / 8 + error < limit:
            leaves += 1
            maxdepth = max(maxdepth, width.bit_length() - h.bit_length())
            continue
        assert v + error < limit and h > 1, (v, h, error, limit)
        step = h//2
        todo.extend((i,j,step) for i in (x,x+step) for j in (y,y+step))
    return leaves, maxdepth
