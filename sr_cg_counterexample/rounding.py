"""Exact first-step CG curvature test with stochastic rounding of Ap alone."""

from fractions import Fraction as F
from itertools import product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def neighbours(q, u):
    """Derive unbiased probabilities on adjacent floats of magnitude in [1, 2)."""
    require(1 < abs(q) < 1 + u, "unexpected binade or neighbours")
    sign = 1 if q > 0 else -1
    outer = (abs(q) - 1) / u
    return ((F(sign), 1 - outer), (sign * (1 + u), outer))


def verify_rounding():
    for name, bits in (("BF16", 7), ("FP16", 10), ("FP32", 23)):
        u = F(1, 2**bits)
        k = 4 / u
        a, b, c = k + 1 + 3 * u / 4, -k, k - 1 - u / 4
        # Sylvester's criterion for A = [[a,b],[b,c]].
        require(a > 0 and a * c - b * b > 0, "matrix is not SPD")
        q = (a + b, b + c)  # p = (1,1)
        require(sum(q) == u / 2, "incorrect exact curvature")
        left, right = (neighbours(x, u) for x in q)
        for x, marginal in zip(q, (left, right)):
            require(sum(v * w for v, w in marginal) == x, "biased marginal")

        masses = {-1: F(0), 0: F(0), 1: F(0)}
        for (x, px), (y, py) in product(left, right):
            masses[(x + y > 0) - (x + y < 0)] += px * py
        require(masses == {-1: F(1, 16), 0: F(6, 16), 1: F(9, 16)}, "wrong sign masses")

        # A positive sum requires the outer left and inner right outcomes.
        # Their intersection is at most the smaller marginal. Nesting the
        # two events attains that bound (the upper Frechet coupling).
        l, r = left[1][1], right[0][1]
        best = min(l, r)
        joint = ((r - best, 1 - l - r + best), (best, l - best))
        require(all(w >= 0 for row in joint for w in row), "invalid coupling")
        require(
            tuple(map(sum, joint)) == (1 - l, l)
            and tuple(map(sum, zip(*joint))) == (r, 1 - r),
            "wrong marginals",
        )
        failure = sum(
            joint[i][j]
            for i, j in product(range(2), repeat=2)
            if left[i][0] + right[j][0] <= 0
        )
        require(failure == 1 - best == F(1, 4), "coupling optimum failed")
        print(
            f"{name} PASS: nonpositive curvature, independent {masses[-1]+masses[0]}, minimum {failure}"
        )


if __name__ == "__main__":
    verify_rounding()
