"""Finite algebra checks for the paper. Python 3.10+, standard library.
The Gram test uses a discrete measure. No claim of asymptotic accuracy.
"""

from decimal import Decimal as D
from decimal import getcontext
from math import prod

getcontext().prec = 110
errors = []


def check(x, y):
    err = abs(x - y) / max(abs(x), abs(y), D("1e-100"))
    if err > D("1e-65"):
        raise ArithmeticError((x, y, err))
    errors.append(err)


def solve(A, b):
    a = [list(row) + [rhs] for row, rhs in zip(A, b)]
    det = D(1)
    for i in range(len(a)):
        k = max(range(i, len(a)), key=lambda j: abs(a[j][i]))
        if i != k:
            a[i], a[k] = a[k], a[i]
            det *= -1
        p = a[i][i]
        det *= p
        a[i] = [v / p for v in a[i]]
        for k in range(len(a)):
            if i != k:
                a[k] = [u - a[k][i] * v for u, v in zip(a[k], a[i])]
    return det, [row[-1] for row in a]


def det(A):
    return solve(A, [D(0)] * len(A))[0]


def kernel(x, y, b):
    return (-b * (x - y) ** 2).exp()


for n in range(2, 10):
    for R in map(D, ("0.6", "1", "4")):
        z = [R * i / n for i in range(n)]
        check(
            det([[kernel(x, y, D(n) / 2) for y in z] for x in z]),
            prod((1 - (-R * R * d / n).exp()) ** (n - d) for d in range(1, n)),
        )
    X = [(D(i) + 1) / (n + 1) for i in range(n)]
    Y = [x * x for x in X]
    b = D(n) / 3

    def signed(X):
        return [-x for x in X[::-1]] + X

    check(
        det([[kernel(x, y, b) for y in signed(Y)] for x in signed(X)]),
        prod(
            det([[kernel(x, y, b) + s * kernel(x, -y, b) for y in Y] for x in X])
            for s in (-1, 1)
        ),
    )

nodes = [D(i) / 16 for i in range(-15, 16)]
r = [(1 - x * x).sqrt() for x in nodes]
for variance in map(D, ("0.02", "0.1", "0.4")):
    B = [[u ** (j + 1) for u in r] for j in range(9)]
    M = [[kernel(x, y, 1 / (4 * variance)) for y in nodes] for x in nodes]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    MB = [[dot(row, v) for row in M] for v in B]
    H = [[dot(u, v) for v in MB] for u in B]

    def gram(n):
        return [row[:n] for row in H[:n]]

    total = insertions = D(0)
    for k in range(1, 9):
        e = [D(-1) ** j for j in range(k + 1)]
        Z, inv_e = solve(gram(k + 1), e)
        T = det(
            [
                [
                    H[i][j] + H[i + 1][j] + H[i][j + 1] + H[i + 1][j + 1]
                    for j in range(k)
                ]
                for i in range(k)
            ]
        )
        check(dot(e, inv_e), T / Z)
        total += dot(e, inv_e).ln()
        insertions += (T / det(gram(k))).ln()
    check(total, insertions + H[0][0].ln() - det(H).ln())
if len(errors) != 59:
    raise ArithmeticError("Unexpected count of finite checks")
print(f"{len(errors)} checks passed. Maximum relative discrepancy {max(errors):.2E}")
