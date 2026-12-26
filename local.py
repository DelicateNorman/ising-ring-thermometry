"""Interval Hessian and local maximum certificate using Taylor arithmetic."""

from flint import arb as A, arb_series as Jet, ctx
from itertools import product

ctx.prec = 128
ctx.cap = 3


def value(b, c, d):
    def phi(x):
        return x * x.log()

    def v(*s):
        t = sum(s)
        return sum(phi(x) * x.log() for x in s) / t - (sum(phi(x) for x in s) / t) ** 2

    T = 1 + b + c + d
    R = 1 + b
    r = c + d
    L = 1 + c
    l = b + d
    U = R * (phi(r) - phi(c) - phi(d)) - r * (phi(R) - phi(b))
    V = L * (phi(l) - phi(b) - phi(d)) - l * (phi(L) - phi(c))
    e = b * c + b * d + c * d + b * c * d
    return (
        v(A(1), b, c, d)
        - (v(R, r) + v(L, l)) / 2
        + (U * U * L * l + V * V * R * r + 2 * U * V * (d - b * c)) / (T * T * T * e)
    )


def evaluate(x, w):
    return value(*(Jet([a, b]) for a, b in zip(x, w)))


def hessian(x):
    B = [evaluate(x, [int(i == j) for j in range(3)]) for i in range(3)]
    S = [[0] * 3 for _ in range(3)]
    for i in range(3):
        S[i][i] = 2 * B[i][2]
        for j in range(i + 1, 3):
            V = evaluate(x, [int(k in (i, j)) for k in range(3)])
            S[i][j] = S[j][i] = V[2] - B[i][2] - B[j][2]
    return S


X = [A("0.05453914431401286994677986230433462495")] * 2 + [
    A("0.11246409320967729154429200660188866828")
]

LOW = A("0.6962880782353")
cut = [q / (2**30) for q in (58560960, 58560960, 120757401)]
R = 2**-13


def need(x):
    if not x:
        raise ArithmeticError("inconclusive or invalid")


def check():
    B = [evaluate(X, [int(i == j) for i in range(3)]) for j in range(3)]
    need(all(abs(a - b) < R / 2 for a, b in zip(X, cut)))
    need(all(abs(y[1]) < A("1e-30") for y in B))
    f = B[0][0]
    need(
        f > LOW
        and A("0.69628807823532099661823259223597") < f
        and f + A("1e-58") < A("0.69628807823532099661823259223599")
    )
    print("central value", f.str(28))
    count = 0
    for i in product(range(-8, 8), repeat=3):
        x = [A(y + (2 * j + 1) * R / 16, R / 16) for y, j in zip(cut, i)]
        S = hessian(x)
        for j in range(3):
            need(S[j][j] + sum(abs(S[j][k]) for k in range(3) if k != j) < -1)
        count += 1
    print("Hessian boxes", count)


def physical():
    b, _, d = (z + A(0, A("4e-30")) for z in X)
    R, r = 1 + b, b + d
    p = 1 / R
    s = d / r
    q = b / (R * r).sqrt()
    rho = p * s - q * q
    y = q * q / (p * s)
    g = (p.log() + 2 * b * q.log() + d * s.log()) / (R + r)
    B = (p * s).log() - y * y.log() / (1 - y) - 2 * g
    D = -y * (y.log() / (1 - y)) ** 2
    h = (p.log() - s.log()) / 2
    J = (p * s / (q * q)).log() / 4
    for name, v, lo, hi in [
        ("rho", rho, "0.62170", "0.62171"),
        ("B", B, "0.17436", "0.17438"),
        ("D", D, "-0.36823", "-0.36821"),
        ("h", h, "0.17113767895", "0.17113767896"),
        ("J", J, "0.90813797547", "0.90813797548"),
    ]:
        need(A(lo) < v < A(hi))
        print(name, v.str(14))
    M = value(*X) + A(0, A("1e-58"))

    def bracket(n):
        return n * B * B + (1 + rho**n) * (D - 2 * M)

    need(bracket(57) < 0 < bracket(58))
    return M, rho, B, D


if __name__ == "__main__":
    check()
    physical()
