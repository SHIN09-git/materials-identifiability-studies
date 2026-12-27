"""Three ideal binary-mixture examples and a worst-direction noise check."""
from decimal import Decimal
from fractions import Fraction as F

from design import estimate, READS
from sphere import arb, spectrum, deficit


def example(k):
    # X and V each place equal weight at 0.5 and 1.5, with different associations.
    readings = []
    for ts, qs, _ in READS:
        t, q = arb(ts), arb(qs)
        value = 0
        for i in (-1, 1):
            for j in (-1, 1):
                mass = arb(1 + k*i*j)/4
                x, v = 1 + arb(i)/2, 1 + arb(j)/2
                value += mass * deficit(spectrum(x, v, q, 25), t)
        readings.append(Decimal(str(float(value))))
    baseline = estimate(readings)
    assert abs(baseline - k) < Decimal("0.014899")
    print(f"score {k:+d}, forecast {baseline:.7f}", end="")
    for sign in (1, -1):
        observations = [y + Decimal(sign * (1 if F(w) > 0 else -1))/10000
                        for y, (_, _, w) in zip(readings, READS)]
        noisy = estimate(observations)
        assert abs(noisy - k) < Decimal("0.0595402")
        print(f", noise {sign:+d} gives {noisy:.7f}", end="")
    print()


if __name__ == "__main__":
    for k in (1, 0, -1):
        example(k)
    gain = sum(abs(F(w)) for _, _, w in READS)
    assert F("0.0595402") + gain * F("0.000001") * (F(3, 8) + F(1, 2)) < F("0.06")
    print("with both log-setting errors <= 1e-6 the absolute error remains below 0.06")
