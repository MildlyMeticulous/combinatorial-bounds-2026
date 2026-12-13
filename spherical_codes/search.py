import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import minimize
from io import BytesIO
from urllib.request import urlopen
from hashlib import sha256

SEEDS = {
    (10, 88): "3df528f78360a5060f335ab953ae5664d0d581e3e92ad6e2fe3d94b1e93948ef",
    (9, 69): "1edde442e1cff2676ddab19d40a9314553f0c8844018a47f18864b3a1fb8dbf0",
    (9, 80): "c4a59a1aba88994adb48a2f7d99ed6c1275ebd9a0e320861b9103336fe6f3631",
}


def norm(x):
    return x / np.linalg.norm(x, axis=1)[:, None]


def run(d, n):
    with urlopen(
        f"https://spherical-codes.org/coordinates/{d}/{n}", timeout=30
    ) as response:
        source = response.read()
    if sha256(source).hexdigest() != SEEDS[d, n]:
        raise ValueError(
            "The public seed changed. Use verify.py for the archived result."
        )
    x = norm(np.loadtxt(BytesIO(source), delimiter=","))

    def worst(y):
        return (y @ y.T - 2 * np.eye(n)).max()

    b = worst(x)

    def fg(z):
        a = z.reshape(n, d)
        y = norm(a)
        e = np.maximum(y @ y.T - 2 * np.eye(n) - t, 0)
        g = e @ y
        return (e * e).sum() * 0.25 * 1e9, (
            (g - (g * y).sum(1)[:, None] * y) / np.linalg.norm(a, axis=1)[:, None]
        ).ravel() * 1e9

    print(d, n, b)
    best = b
    best_x = x.copy()
    for gap in (1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 1e-9):
        t = best - gap
        r = minimize(
            fg,
            x.ravel(),
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=2000, ftol=1e-16, gtol=1e-13),
        )
        x = norm(r.x.reshape(n, d))
        v = worst(x)
        if v < best:
            best = v
            best_x = x.copy()
            np.savetxt(
                f"trial_{d}_{n}.txt", np.rint(x * 10**14).astype(np.int64), fmt="%d"
            )
    x = norm(np.rint(best_x * 10**14))
    lo = best - 0.00015
    for _ in range(20):
        t = (lo + best) / 2
        r = minimize(
            fg,
            x.ravel(),
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=3500, ftol=1e-17, gtol=1e-13),
        )
        x = norm(r.x.reshape(n, d))
        v = worst(x)
        if v < best:
            best = v
            best_x = x.copy()
            np.savetxt(
                f"trial_{d}_{n}.txt", np.rint(x * 10**14).astype(np.int64), fmt="%d"
            )
        if v > t + 1e-12:
            lo = t
        if best - lo < 1e-10:
            break
    print("polish", d, n, best, b - best)


for shape in [(10, 88), (9, 80), (9, 69)]:
    run(*shape)
