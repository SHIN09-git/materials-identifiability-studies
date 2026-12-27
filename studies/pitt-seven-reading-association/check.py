"""Prove upper and lower bounds for the reference-centered association score."""
from fractions import Fraction as F
from flint import arb
from sphere import PI, spectrum, deficit, cutoff
from chebyshev import nodes, enclose
from design import OFFSET, READS, signed_cloud

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def ball(r):
    return arb(r.numerator)/r.denominator


def upper():
    n = 32
    inputs = [1+z/2 for z in nodes(n)]
    design = [(arb(t), arb(q), arb(w)) for t,q,w in READS]
    assert all(F(t) > 0 and F(1,4) <= F(q) <= 4 for t,q,_ in READS)
    gain = sum(abs(w) for _, _, w in design)
    rho = arb("3.5")
    assert 1 - (rho + 1/rho)/4 > 0
    size = abs(arb(OFFSET)) + gain + (rho + 1/rho)/2
    values = []
    for x in inputs:
        data = []
        for v in inputs:
            approx = arb(OFFSET)
            for t, q, w in design:
                approx += w * deficit(spectrum(x, v, q, cutoff(t)), t)
            data.append(approx - 4*(x-1)*(v-1))
        values.append(data)
    target = arb("0.0595402")
    result = enclose(values, rho, size, gain*arb(-45).exp(), target-gain/10000)
    print(f"seven reads, error < 0.0595402 including noise, boxes/depth {result}", flush=True)


def lower():
    law = signed_cloud()
    assert all(F(1,2) <= w <= F(3,2) for x,v,_ in law for w in (x,v))
    assert sum(p for _,_,p in law) == 0 and sum(abs(p) for _,_,p in law) == 1
    scale = F("1.0000002")
    objective = sum(p*4*(x-1)*(v-1) for x,v,p in law)
    assert objective / scale > F("0.0595401")
    assert F(8, 2**17) < F(1,10000)
    assert (-arb(128)/(arb("22.5")/PI**2+6)).exp() < arb("0.0001")
    print("signed witness, objective > 0.0595401 after scaling; both time tails covered", flush=True)
    rho = arb("2.5")
    log2 = arb(2).log()
    assert (rho-1/rho)*log2 < PI/2
    cloud = [(ball(x),ball(v),ball(p)) for x,v,p in law]
    for early, n, starts in [(False, 40, [-5,-1,3]), (True, 24, [-17,-13,-9])]:
        # Rows index inverse control q, columns index time t.
        z = nodes(n)
        qs = [(2*log2*u).exp() for u in z]
        times = [[((k+2+2*u)*log2).exp() for u in z] for k in starts]
        tables = [[] for _ in starts]
        modes = 300 if early else cutoff(arb(2)**min(starts))
        counts = [[modes if early else min(modes, cutoff(t)) for t in panel] for panel in times]
        if early:
            beta2 = sum(abs(p)*(20*x/v)**2 for x,v,p in cloud)
            omitted = 2*beta2 / ((modes-1)**3 * PI**4) / (1-1/(4*(modes*PI)**2))
        else:
            omitted = arb(-45).exp()
        for q in qs:
            blocks = [(p,spectrum(x,v,q,modes)) for x,v,p in cloud]
            for table, ts, ks in zip(tables, times, counts):
                table.append([sum(p * deficit(spec, t, k) for p,spec in blocks)
                              for t,k in zip(ts,ks)])
        for k, data in zip(starts, tables):
            result = enclose(data, rho, 1, omitted, ball(scale)/10000)
            print(f"log2 time [{k}, {k+4}] witness bound passed, boxes/depth {result}", flush=True)
    print("all times and controls covered; minimax error > 0.0595401")


if __name__ == "__main__":
    upper()
    lower()
