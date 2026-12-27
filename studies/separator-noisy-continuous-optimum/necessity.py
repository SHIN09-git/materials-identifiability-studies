"""Finite exact checks for the adaptive lower bound with one fewer reading."""
from fractions import Fraction as F
from math import prod

from check import A, CASES

# Interlaced test locations and zeros of a trial real Blaschke product.
TRIAL = {
    3: "0.5 0.518447168615 0.565729617397 0.617324231619 0.6401",
    4: "0.5 0.512472422509 0.548035858058 0.600458158409 0.657894907238 0.703550052966 0.7211",
    5: "0.5 0.508624851493 0.533927859858 0.573981496436 0.62493999712 0.680422631086 "
       "0.731465857773 0.767854733904 0.7811",
    6: "0.5 0.506244760398 0.524761037496 0.554821638315 0.594980446044 0.642767454061 "
       "0.694392568272 0.744653725574 0.787310738563 0.816107212003 0.8263",
}

FLOORS = {3: "0.0738", 4: "0.0336", 5: "0.0157", 6: "0.0074"}


def bound(k):
    z = list(map(F, TRIAL[k].split()))
    roots = z[1::2]
    assert len(z) == 2*(k-1)+1 and z[0] == F(1,2) < z[-1] <= 1
    assert all(a < b for a,b in zip(z,z[1:]))
    eps = F(1,10**k)
    tau = F(19,10)*eps
    assert 0 < tau < 1 and tau/(2*(1-tau)) < eps

    def test(x):
        return prod((s-x)/(s+x) for s in roots)

    assert all((-1)**i * test(v) > tau for i,v in enumerate(z[::2]))
    maxima = [abs(test(z[0])), abs(test(z[-1]))]
    for lo,hi in zip(roots,roots[1:]):
        for _ in range(60):
            x = (lo+hi)/2
            if sum(r/(x*x-r*r) for r in roots) > 0:
                lo = x
            else:
                hi = x
        maxima.append(prod(max(abs((r-x)/(r+x)) for x in [lo,hi]) for r in roots))
    U = max(maxima)
    assert U > tau and tau * test(A) / (2*U) > F(FLOORS[k])
    assert F(FLOORS[k]) > F(101,100)*F(CASES[k][2]+1,10**14)
    print(f"noise 1e-{k}: at most {k-1} adaptive reads force error > {FLOORS[k]}")


if __name__ == "__main__":
    for k in CASES:
        bound(k)
