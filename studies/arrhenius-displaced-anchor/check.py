"""Rational certificates for displaced probes, including two noisy power-share rules."""
from fractions import Fraction as F
from math import prod, log

if not __debug__:
    raise RuntimeError("Enable assertions for this replay.")

X0 = F(1,49)
Q = F(1001,1000)
# Settings t, residual constant and log weights, first sign, all but last switch,
# lower endpoint in units 1e-18 and a conservative percent reduction.
CASES = {
    1: ("2/3 0.8055",
        "0.018794898414604227831170797316 -0.86159764678037881253288880929 "
        "0.84304734175684916969903491136", -1,
        "0.3401128117475847946182758258499065 0.809379767318187590177788550979293 "
        "0.9639313800965703208345018638782342",
        8275808150130776, 82),
    2: ("0.545 2/3 0.792",
        "-0.0087061427929020758961383022646 0.24865477837062707009089897227 "
        "-1.3067680937184736351650342632 1.0697152523264400784001880314", 1,
        "0.2702714721816213535339373731194002 0.7014863594506037718785608083775654 "
        "0.9131652901764944678659339205114137 0.9781838594579268009174067493918753",
        4309150820297244, 44)
}


def law(n):
    t, b, *_ = CASES[n]
    xs = [((1-v)/(1+v))**2 for v in map(F,t.split())]
    coeffs = list(map(F,b.split()))
    return xs, coeffs[0], coeffs[1:]


def estimate(n, reports):
    """Convenience evaluation at x=1/49. The proof uses the exact coefficients."""
    xs, _, weights = law(n)
    return .5+sum(float(b)*(.5*log(float(x))-log(float(y)))
                  for x,b,y in zip(xs, weights, reports, strict=True))


def signed_intervals(n):
    first, s = CASES[n][2:4]
    switches = list(map(F,s.split()))
    signs = [first*(-1)**i for i in range(len(switches)+2)]
    # Solve the zero-mean constraint for the final switch.
    edges = [F(0)]+switches+[F(0),F(1)]
    total = sum(z*(u-l) for z,l,u in zip(signs, edges[:-1], edges[1:], strict=True))
    switches.append(-total/(signs[-2]-signs[-1]))
    edges = [F(0)]+switches+[F(1)]
    pairs = list(zip(signs,edges[:-1],edges[1:],strict=True))
    assert all(l < u for z,l,u in pairs) and sum(z*(u-l) for z,l,u in pairs) == 0
    return switches, pairs


def certify(n):
    xs, b0, weights = law(n)
    assert all(F(1,25) <= x < 1 for x in xs[:n]) and 0 < xs[-1] < X0
    assert len(set(xs)) == n+1
    z, pairs = signed_intervals(n)
    assert len(z) == len(xs)+2
    gap = F(0)
    cs = [1-x for x in xs]
    for b,c in zip(weights,cs,strict=True):
        ratio = prod(((1-c*l)/(1-c*u))**s for s,l,u in pairs)
        assert 1/Q**2 <= ratio <= Q**2
        gap += abs(b)*(Q**2/ratio**(1 if b > 0 else -1)-1)/2
    c0 = 1-X0

    def residual(v):
        return X0/(1-c0*v)**2-b0-sum(b*c/(1-c*v) for b,c in zip(weights,cs,strict=True))

    delta = F(1,10**23)
    assert 0 < z[0]-delta and z[-1]+delta < 1
    assert all(a+delta < b-delta for a,b in zip(z,z[1:]))
    for y,(sign,l,u) in zip(z,pairs[:-1],strict=True):
        assert y == u and sign*residual(y-delta) > 0 > sign*residual(y+delta)
    sup = 1/X0+abs(b0)+sum(abs(b)*c/(1-c) for b,c in zip(weights,cs,strict=True))
    gap += len(z)*2*delta*sup
    lower = sum(s*X0*(u-l)/((1-c0*l)*(1-c0*u)) for s,l,u in pairs)/2
    upper = lower+gap
    floor, saving = CASES[n][4:]
    assert F(floor,10**18) < lower <= upper < F(floor+1,10**18)
    local_floor = F(9,32)/6**n
    assert upper < local_floor*(1-F(saving,100))
    print(f"{n} band + 1 displaced, contrasts", *xs)
    print(f"  sharp radius in ({floor},{floor+1}) x 1e-18; "
          f"reduction > {saving}% vs exact local floor {local_floor}")


def exact_example():
    # Equal-volume directional model, t0=3/4, three exact probes in [0,2/3]
    # and a noisy on-target observation.
    t = F(3,4)
    tau = F(9,10000)
    assert (1+tau)/(1-tau) == F(10009,9991)

    def radius(q):
        A = t*t*q**3
        T = 1/t-t+F(3,2)*(1/q-q)
        y = min(F(1),tau/A)
        return A*(1+2*T*y-y*y)/(2*(1-A*A*y*y))

    q = F(1,5)
    assert F(1,6) < q < t and t*t*q**4 == tau
    setting = (t-q)/(1-q*t)
    assert ((1-setting)/(1+setting))**2 == F(9,196)
    assert radius(q) == F(916500,99999919) < radius(F(1,6)) == F(2863969,299999757)
    print("three exact band probes + noisy local: optimal cluster x=9/196")
    print("  radius", radius(q), "vs nearest endpoint", radius(F(1,6)))

    # For an exact displaced observation following any fixed band design,
    # the derivative-canceling distance solves (1/q-q)/2=T.
    # The actual optimum is slightly closer to the target.
    Ab, Tb = F(1,384), F(28,3)
    def eq(z):
        return (1/z-z)/2-Tb-z*(1-Ab**2*z*z)/(1+Ab**2*z**4)
    l, u = F(5,100), F(6,100)
    assert eq(l) > 0 > eq(u)
    for _ in range(90):
        mid = (l+u)/2
        if eq(mid) > 0:
            l = mid
        else:
            u = mid
    # At this root the derivative-maximizing free Schur value is q.
    lo = Ab*l/2*(1+((1/u-u)/2-Tb)*l)
    hi = Ab*u/2*(1+((1/l-l)/2-Tb)*u)
    assert 0 < lo < hi < F(1,10000)
    print(f"exact displaced optimum: distance {float(l):.12f}, radius {float(lo):.12f}")


if __name__ == "__main__":
    for count in CASES:
        certify(count)
    exact_example()
