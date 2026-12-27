"""Independent finite tests for #10728. Python 3.10+ and NumPy.
Direct quadrature is a floating-point diagnostic, not interval certification.
"""

from functools import lru_cache
from math import log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss


@lru_cache(None)
def rule(n, radius):
    x, w = leggauss(n)
    return radius * x, radius * w


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def gaussian(v, x, sigma):
    return np.exp(-0.5 * ((v[:, None] - x[None, :]) / sigma) ** 2) / (
        sigma * sqrt(2 * pi)
    )


def kernel_test():
    # Build normalized inner products from the observation variable.
    # Compare (i) actual smoothing, (ii) parity blocks, (iii) signed HCIZ grid.
    worst = 0.0
    controls = []
    for m in (1, 2, 4, 7):
        x = (np.arange(m) + 0.5) / m
        z = np.r_[-x[::-1], x]
        N = len(z)
        for tau in (0.45, 1.0, 1.7):
            sigma = tau / sqrt(m)
            v, w = rule(200, 1 + 11 * sigma)
            g = gaussian(v, z, sigma)
            data = 2 * sqrt(pi) * sigma * g.T @ (w[:, None] * g)

            def full(t):
                return np.exp(-N * (z[:, None] - z[None, :]) ** 2 / (2 * t))

            def blocks(b):
                a = np.exp(-b * (x[:, None] - x[None, :]) ** 2)
                c = np.exp(-b * (x[:, None] + x[None, :]) ** 2)
                return a + c, a - c

            def err(a, b):
                return np.max(np.abs(a - b))

            h0 = m * sigma**2
            h = 4 * h0
            even, odd = blocks(m / h)
            pos = data[m:, m:]
            ref = data[m:, :m][:, ::-1]
            diffs = [err(data, full(h)), err(even, pos + ref), err(odd, pos - ref)]
            require(np.isfinite(diffs).all(), diffs)
            worst = max(worst, *diffs)
            # Negative controls reproduce two incorrect scale conventions.
            old = blocks(m / (2 * h0))[0]
            oldfull = full(h0)
            controls.append(
                (
                    err(old, pos + ref),
                    err(old, oldfull[m:, m:] + oldfull[m:, :m][:, ::-1]),
                    err(data, oldfull),
                )
            )
    require(worst < 1e-12, worst)
    mins = np.min(controls, axis=0)
    require(min(mins) > 1e-5, mins)
    print("12 kernel cases, max absolute error", float(worst))
    print("Negative controls, minimum discrepancies (Gram, reflection, combined)", mins)


def determinant_test():
    # Use the product on an equally spaced grid independently of parity blocks.
    for m in (1, 2, 3, 5, 8, 12, 16, 24):
        N = 2 * m
        # Shorter correlation length for conditioning at large m.
        sigma = 0.35 / sqrt(m) if m <= 5 else 0.7 / N
        h = 4 * m * sigma**2
        z = (np.arange(N) + 0.5) / N - 0.5
        a = np.exp(-((z[:, None] - z[None, :]) ** 2) / (4 * sigma**2))
        d = np.arange(1, N)
        val = np.sum((N - d) * np.log(-np.expm1(-d / (N * h))))
        sign, actual = np.linalg.slogdet(a)
        require(sign == 1 and abs(actual - val) < 2e-8, (m, actual, val))
    print("8 grid products passed")


def direct(L, n):
    # Disk x=sin(alpha), y=cos(alpha)*sin(theta). Use the gradient
    # of each potential on the surface, no lowering operator or Gram ratio.
    alpha, wa = rule(n, pi / 2)
    theta, wt = rule(n, pi / 2)
    x, r = np.sin(alpha), np.cos(alpha)
    y = r[:, None] * np.sin(theta)
    z = r[:, None] * np.cos(theta)
    u = sqrt(3) / 2 * y + 0.5 * z
    B = []
    for ell in range(1, L + 1):
        p = Legendre.basis(ell)
        bz = (ell + 1) * z * p(u) - (0.5 - z * u) * p.deriv()(u)
        B.append((bz * z) @ wt / sqrt(ell + 1))
    sigma = 1 / sqrt(L)
    v, wv = rule(3 * n, 1 + 11 * sigma)
    A = np.sqrt(wv)[:, None] * gaussian(v, x, sigma) * (r * wa)
    s = np.linalg.svd(A @ np.array(B).T, compute_uv=False)[-1]
    physical = -log(s) / L
    if L != 4:
        return physical, None
    # Evaluate the scalar minimum by QR and an equality constraint.
    U = A @ np.column_stack([r ** (j + 1) for j in range(L + 1)])
    R = np.linalg.qr(U, mode="r")
    scalar = log(np.linalg.norm(np.linalg.solve(R.T, (-1.0) ** np.arange(L + 1)))) / L
    return physical, scalar


def disk_test():
    # Intervals from Zhang & Cui section 22, commit b1fd6318.
    for L, lo in [(2, 1.4878513), (4, 2.1744329), (8, 2.8754939)]:
        a, b = direct(L, 72), direct(L, 112)
        print("L", L, "physical", a[0], b[0])
        for p, q in (a, b):
            require(lo < p < lo + 1e-7, (L, p))
            if L == 4:
                require(4.20416 < q < 4.20417, q)
        if L == 4:
            print("L=4 scalar", a[1], b[1])


if __name__ == "__main__":
    print("NumPy", np.__version__)
    kernel_test()
    determinant_test()
    disk_test()
    print("All independent tests passed")
