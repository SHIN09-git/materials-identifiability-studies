"""Optional high precision *numerical* experiment. Requires mpmath 1.3.0."""
from math import factorial
import mpmath as mp

from check import coefficients


def scalar(p):
    return mp.mpf(p.numerator) / p.denominator


def weights(nodes, power):
    """One monomial coefficient of all cardinal polynomials, by synthetic division."""
    p = [mp.mpf(1)]
    for x in nodes:
        p = [0] + p
        for j in range(len(p)-1):
            p[j] -= x * p[j+1]
    result = []
    for k, x in enumerate(nodes):
        a = p[-1]
        for i in range(len(p)-2, power, -1):
            a = p[i] + x*a
        result.append(a / mp.fprod(x-y for j, y in enumerate(nodes) if j != k))
    return result


def modes(u, z, c, m):
    beta = c*z / 3
    for j in range(m):
        # Here 0 < beta < 1, hence the root lies in (j*pi, (j+1/2)*pi).
        f = lambda x: x*mp.cos(x) - (1-beta)*mp.sin(x)
        guess = (j + (mp.sqrt(3*beta)/mp.pi if not j else mp.mpf("0.45"))) * mp.pi
        root = mp.findroot(f, guess)
        assert j*mp.pi < root < (j+mp.mpf("0.5"))*mp.pi
        weight = 6 * beta**2 / (root**2 * (root**2 + beta**2 - beta))
        yield weight, (u/z)*root**2


def stress(degree=100, modes_used=3):
    nodes = [(1 + mp.mpf(i)/degree)/4 for i in range(degree+1)]
    cases = [(8, 1), (12, 1), (16, 2)]
    # Each law gives half mass to each of two points; compare their responses.
    cloud = [(1, 2, 1), (2, 3, 1), (1, 3, -1), (2, 2, -1)]
    times = list(map(mp.mpf, range(16, 33)))
    data = []
    for c in nodes:
        spectra = [(p, list(modes(mp.mpf(u), mp.mpf(z), c, modes_used))) for u, z, p in cloud]
        data.append([mp.fsum(p*w*mp.exp(-s*t)/2 for p, spec in spectra for w, s in spec)
                     for t in times])
    out = []
    for m, j in cases:
        wc = weights(nodes, m)
        wt = weights(times, m-j)
        scale = (-1)**m * factorial(m-j) / scalar(coefficients(m, j))
        true = mp.fsum(p*u**(m-j)*z**j for u,z,p in cloud)/2
        val = scale * mp.fsum(w*mp.fdot(wt, row) for w, row in zip(wc, data))
        gain = abs(scale) * mp.fsum(map(abs, wc)) * mp.fsum(map(abs, wt))
        tail = 2 * gain * mp.exp(-16 * (modes_used * mp.pi)**2 / 3)
        out.append((m, j, true, val, abs(val-true)/true, gain, tail))
    return out


if __name__ == "__main__":
    mp.mp.dps = 170
    low = stress()
    mp.mp.dps = 220
    high = stress()
    print("m  j  true  estimate  relative_error  linear_gain  modal_tail_after_gain")
    for row, earlier in zip(high, low):
        assert abs(row[3] - earlier[3]) < mp.mpf("1e-35")
        print(*[mp.nstr(x, 8) for x in row])
