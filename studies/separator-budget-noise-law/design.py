"""Numerical designs for the uniform rate. Requires mpmath, not interval arithmetic."""
import mpmath as mp


def rates(a, left, b):
    """Kappa and gamma, in parameter notation with 0 < a < left < b."""
    if not 0 < a < left < b:
        raise ValueError("expected 0 < a < left < b")
    m = (left/b)**2
    c = mp.pi/mp.ellipk(1-m)
    return c*mp.ellipk(m), c*mp.ellipf(mp.asin(a/left), m)


def roots(left, b, n):
    param = 1-(left/b)**2
    step = mp.ellipk(param)/(2*n)
    return [b*mp.ellipfun("dn", (2*i-1)*step, param) for i in range(n, 0, -1)]


def product(x, xs):
    return mp.fprod((x-r)/(x+r) for r in xs)


def rule(a, left, right, eps, n):
    """Return a rate-optimal affine estimator and diagnostics. Supply decimals as strings."""
    a, left, right, eps = map(mp.mpf, (a, left, right, eps))
    if not 0 < a < left < right or not 0 < eps < .5 or not isinstance(n, int) or n < 1:
        raise ValueError("require 0 < a < left < right, 0 < eps < 1/2 and integer n >= 1")
    L = -mp.log(eps)
    kap, gam = rates(a, left, right)
    kstar = L/kap
    k = min(n, int(mp.ceil(kstar)))
    if n >= kstar:
        b = right
        exponent = L*gam/kap
    else:
        lo, hi = left, right
        for _ in range(mp.mp.prec):
            mid = (lo+hi)/2
            if mid in (lo, hi):
                break
            if n*rates(a, left, mid)[0] > L:
                lo = mid
            else:
                hi = mid
        b = (lo+hi)/2
        if b <= left or abs(n*rates(a, left, b)[0]-L) > mp.sqrt(mp.eps)*(1+L):
            raise ArithmeticError("increase mp.mp.dps to resolve the short interval")
        exponent = n*rates(a, left, b)[1]
    xs = roots(left, b, k)
    if len(set(xs)) != k or xs[0] <= left or xs[-1] >= b:
        raise ArithmeticError("increase mp.mp.dps to separate the roots")
    base = product(a, xs)
    weights = [-base/product(x, [a]+xs[:j]+xs[j+1:]) for j, x in enumerate(xs)]
    noise_gain = mp.fsum(abs(w) for w in weights)
    error = abs(base)/2+eps*noise_gain
    return dict(xs=xs, weights=weights, offset=base/2, upper=error, noise_gain=noise_gain,
                D=exponent, b=b, threshold=kstar)


def predict(design, reports):
    return design["offset"]+mp.fsum(w*mp.mpf(z) for w, z in
                                    zip(design["weights"], reports, strict=True))


def stress(a, left, right, eps, n):
    a, left, right, eps = map(mp.mpf, (a, left, right, eps))
    d = rule(a, left, right, eps, n)
    xs, b = d["xs"], d["b"]
    k = len(xs)
    kap, gam = rates(a, left, b)
    # Independent maxima from the log-derivative zeros of this product.
    peaks = [product(left, xs)]
    for low, high in zip(xs, xs[1:]):
        for _ in range(100):
            mid = (low+high)/2
            if mp.fsum(r/(mid**2-r**2) for r in xs) > 0:
                low = mid
            else:
                high = mid
        peaks.append(product((low+high)/2, xs))
    peaks.append(product(b, xs))
    assert all(z*zz < 0 for z, zz in zip(peaks, peaks[1:]))
    spread = max(abs(abs(z/peaks[0])-1) for z in peaks)
    assert spread < mp.mpf("1e-33"), spread
    # Regression on test geometries, including adverse errors of both signs.
    for ts in ((0,), (mp.inf,), (mp.mpf(".02"), mp.mpf(".6"), 2, 180)):
        def f(x):
            return mp.fsum(x*x/(x*x+t) for t in ts)/len(ts)

        for side in (-1, 1):
            vals = [f(x)+side*mp.sign(w)*eps for x, w in zip(xs, d["weights"], strict=True)]
            error = abs(predict(d, vals)-f(a))
            assert error <= d["upper"]*(1+mp.mpf("1e-33"))
    return [str(n), str(k), mp.nstr(b, 9), mp.nstr(d["upper"], 9),
            mp.nstr(d["upper"]*mp.exp(d["D"]), 6),
            mp.nstr(abs(peaks[0])*mp.exp(k*kap), 7),
            mp.nstr(abs(product(a, xs))*mp.exp(k*gam), 7)]


if __name__ == "__main__":
    mp.mp.dps = 100
    for a, left, right, eps, ns in [
        (".25", ".5", "1", "1e-4", [1, 2, 3, 4, 7]),
        (".25", ".5", "1", "1e-30", [1, 6, 12, 20, 28, 29, 45]),
        (".07", ".1", ".98", "1e-12", [2, 6, 20, 24]),
    ]:
        print("target, left, right, cap:", a, left, right, eps)
        print("budget  used  b  upper  upper*exp(D)  m*exp(k*kappa)  |B(a)|*exp(k*gamma)")
        for n in ns:
            print("  ".join(stress(a, left, right, eps, n)))
