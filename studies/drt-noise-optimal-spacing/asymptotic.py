"""Enclose constants of the small-noise expansion from the noiseless certificate."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def replay():
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    path = Path(__file__).resolve().parents[1] / "drt-global-two-frequency" / "check.py"
    spec = spec_from_file_location("noiseless_certificate", path)
    base = module_from_spec(spec)
    spec.loader.exec_module(base)
    a = F(1, 2)
    z = base.root_box(base.CENTER, F(1, 10**30), a)
    base.envelope(z, a)
    s, E, p1, p2, p3, *_ = z
    (r0, b0), (r1, b1) = base.supports(z, a)
    drift = (b1 - b0) / (r0 - r1)
    C = (r0 * b1 - r1 * b0) / (r0 - r1)
    w = base.I("1.80504689972255495", "1.80504689972255496")
    assert s.inside(w.lo**2, w.hi**2)
    M = abs(p2 - 2 * s * E) / w + abs(p3 - s * p1) / s
    k = base.I("12.081", "12.083")
    assert drift.inside("0.14679150", "0.14679151")
    assert C.inside("0.00400312079", "0.00400312080")
    print("C in (0.00400312079, 0.00400312080); product drift in (0.14679150, 0.14679151)")
    assert (M / (2 * C)).inside(k.lo**3, k.hi**3)
    print("k in (12.081, 12.083)")
    assert (3 * C * k * k).inside("1.752", "1.754")
    print("leading noise cost in (1.752, 1.754)")


if __name__ == "__main__":
    replay()
