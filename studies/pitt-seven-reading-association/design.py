"""Seven readings and the least distinguishable signed mixture used for the proof.

Decimal strings define the exact mathematical inputs. q is the inverse rate
multiplier. The two parts of the witness are normalized by their own sums.
"""
from decimal import Decimal
from fractions import Fraction

OFFSET = "-0.7806242919322524"
READS = [
    ("1.0354585981816393", "0.25", "25.94680415915583"),
    ("1.1696742035930974", "1.0782022609796218", "-55.60922205291221"),
    ("1.3208265736080431", "4", "23.177025470896975"),
    ("3.0734587713615458", "0.25", "48.02249583762124"),
    ("5.071855531682882", "1.237615005834796", "-114.75098752014634"),
    ("9.66967028969376", "4", "69.93241576066917"),
    ("16.183810990884705", "1.621133547330465", "108.98091127579013"),
]
CLOUD = [
    ("0.5", "1.034257902927616", "-0.05520308136969912"),
    ("0.5908236999731371", "1.411515634571215", "0.09153652018153952"),
    ("0.6081763776452405", "0.5", "0.023881173877342492"),
    ("0.6129011375285072", "0.6792849171807257", "0.00418218310824778"),
    ("0.9342809770906897", "0.5", "-0.05691274387819014"),
    ("0.9625126924480272", "1.5", "-0.17483249948809998"),
    ("1.2574954945294012", "0.7892712623942477", "0.14740370942243528"),
    ("1.2596773948725497", "1.169465333615499", "0.1390857643238413"),
    ("1.3463937255855927", "0.5", "0.02930879821397843"),
    ("1.5", "0.8727879979670081", "-0.21305167526401078"),
    ("1.5", "1.5", "0.06460185087261518"),
]


def signed_cloud():
    raw = [tuple(map(Fraction, row)) for row in CLOUD]
    pos = sum(z for _, _, z in raw if z > 0)
    neg = sum(-z for _, _, z in raw if z < 0)
    return [(x, v, z / (2 * (pos if z > 0 else neg))) for x, v, z in raw]


def estimate(readings):
    """Evaluate the affine rule and clip to the physical range. Input order is READS."""
    if len(readings) != 7:
        raise ValueError("Expected the seven normalized remaining deficits in order.")
    obs = [Decimal(str(x)) for x in readings]
    if not all(x.is_finite() for x in obs):
        raise ValueError("Readings must be finite.")
    value = Decimal(OFFSET) + sum(Decimal(w) * y for (_, _, w), y in zip(READS, obs))
    return max(Decimal(-1), min(Decimal(1), value))
