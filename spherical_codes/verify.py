"""Exact verification of normalised integer spherical codes. Python 3.10+."""

from pathlib import Path
from itertools import combinations
from math import isqrt
from fractions import Fraction
import sys

# Upper bounds in trillionths, Henry Cohn's table retrieved 2026-12-13.
TABLE = {(10, 88): 318769543536, (9, 69): 322775636158, (9, 80): 332666801714}
DEN = 10**12


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


DIGITS = 60
SCALE = 10**DIGITS
CLAIMS = {(10, 88): 318729772526, (9, 69): 322766827889, (9, 80): 332664978076}


def coordinate(x, norm2):
    """Round x/sqrt(norm2) to 60 places by comparing squared midpoints."""
    square = (x * SCALE) ** 2
    q = isqrt(square // norm2)
    diff = 4 * square - norm2 * (2 * q + 1) ** 2
    if diff > 0 or (diff == 0 and q % 2):
        q += 1
    return -q if x < 0 else q


def decimal(q):
    return f"{'-' if q<0 else ''}{abs(q)//SCALE}.{abs(q)%SCALE:0{DIGITS}d}"


def check(d, n, old, export=False):
    path = Path(__file__).with_name(f"{d}_{n}.txt")
    rows = [
        list(map(int, line.split()))
        for line in path.read_text(encoding="ascii").splitlines()
    ]
    if len(rows) != n or any(len(r) != d or not any(r) for r in rows):
        raise ValueError("invalid dimensions or zero vector")
    csv_path = path.with_name(f"{d}_{n}_unit.csv")
    unit = [[coordinate(x, dot(r, r)) for x in r] for r in rows]
    encoded = "".join(",".join(map(decimal, r)) + "\n" for r in unit)
    if export:
        csv_path.write_text(encoded, encoding="utf-8", newline="\n")
    text = csv_path.read_text(encoding="utf-8")
    if text != encoded:
        raise ValueError(f"{csv_path.name} differs from rounded witness")
    # Re-read the actual decimal coordinates as scaled integers.
    parsed = [
        [int(x.replace(".", "")) for x in line.split(",")] for line in text.splitlines()
    ]
    if any(abs(dot(r, r) - SCALE**2) > d * SCALE for r in parsed):
        raise ValueError("unit norm tolerance exceeded")
    for name, points in ((path.name, rows), (csv_path.name, parsed)):
        certify(points, name, n, old, CLAIMS[d, n])


def certify(rows, name, n, old, claim):
    norms = [dot(r, r) for r in rows]
    worst = Fraction(0)
    pair = None
    count = 0
    for i, j in combinations(range(n), 2):
        count += 1
        p = dot(rows[i], rows[j])
        if p <= 0:  # Automatically below a positive upper bound.
            continue
        q = Fraction(p * p, norms[i] * norms[j])
        if q > worst:
            worst, pair = q, (i, j)
    if pair is None or count != n * (n - 1) // 2:
        raise ValueError("incomplete certificate")
    # Round sqrt(worst) upwards to the table's precision, without floats.
    z = worst * DEN**2
    upper = isqrt(z.numerator // z.denominator)
    if upper**2 < z:
        upper += 1
    if not ((upper - 1) ** 2 < z <= upper**2 and upper == claim < old):
        raise ValueError("no strict improvement")
    print(
        f"PASS {name} pairs={count} worst={pair} upper=0.{upper:012d} table=0.{old:012d} gain={(old-upper)}/{DEN}"
    )


def verify_all(export=False):
    for shape, bound in TABLE.items():
        check(*shape, bound, export=export)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--export"]):
        raise SystemExit("usage: python3 verify.py [--export]")
    verify_all(export=sys.argv[1:] == ["--export"])
