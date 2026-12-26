"""Closed-cube exhaustion for the two-state norm curvature.

Only the choice of split uses rounded floating arithmetic. All endpoints
are dyadics with at most 30 fractional bits, checked at each split.
"""

from flint import arb as A, ctx

ctx.prec = 128
from functools import lru_cache
from local import cut, R, need, LOW

from collections import Counter


@lru_cache(None)
def box(x, y):
    return A(x).union(A(y)) if x != y else A(x)


ZERO = A(0)
ONE = A(1)


@lru_cache(None)
def parts(x, y):
    a = box(x, y)
    if x > 0:
        l = A(x).log().union(A(y).log())
        return a, a * l, a * l * l, l
    h = A(y).log()
    # x log x and x log² x are monotone on [0,1/8].
    if y <= 0.125:
        return a, ZERO.union(h * y), ZERO.union(h * h * y), None
    # For x in [0,2] the ranges lie in [-1/2,2] and [0,1].
    return a, A(-0.5).union(A(2)), ZERO.union(ONE), None


def gV(stats, T):
    m = sum(a[1] for a in stats) / T
    v = sum(a[2] for a in stats) / T - m * m
    return m, v


def P(l, h):
    """Value and auxiliary expressions for the scaled derivative."""
    (
        b,
        c,
        d,
    ) = l
    (
        B,
        C,
        D,
    ) = h
    p = [
        parts(*x)
        for x in [
            (1.0, 1.0),
            (b, B),
            (c, C),
            (d, D),
            (1 + b, 1 + B),
            (c + d, C + D),
            (1 + c, 1 + C),
            (b + d, B + D),
        ]
    ]
    a, b, c, d, L, r, R, s = (x[0] for x in p)
    T = ONE + b + c + d
    m, v = gV(p[:4], T)
    m1, v1 = gV(p[4:6], T)
    m2, v2 = gV(p[6:8], T)
    U = L * (p[5][1] - p[2][1] - p[3][1]) - r * (p[4][1] - p[1][1])
    V = R * (p[7][1] - p[1][1] - p[3][1]) - s * (p[6][1] - p[2][1])
    D = d - b * c
    E = b * c + b * d + c * d + b * c * d
    U1 = U * R * s + D * V
    V1 = V * L * r + D * U
    W = U * U1 + V * V1
    S = T * T * T * E
    F = v - (v1 + v2) / 2 + W / S
    return F, (m, v, m1, v1, m2, v2, p, T, U, V, D, E, W, S, U1, V1)


def der(t):
    """Three derivatives of F, each multiplied by the common T."""
    m, v, m1, v1, m2, v2, p, T, U, V, D, E, W, S, U1, V1 = t
    a, b, c, d, L, r, R, s = (x[0] for x in p)

    def deriv(m, v, k):
        z = p[k][3] - m
        return (z * z + 2 * z - v) / T

    P1 = p[5][1] - p[2][1] - p[3][1]
    P2 = p[7][1] - p[1][1] - p[3][1]
    P3 = p[4][1] - p[1][1]
    P4 = p[6][1] - p[2][1]
    for i, (j, k, x, y, z) in enumerate(
        [(4, 7, c, d, -c), (5, 6, b, d, -b), (5, 7, b, c, ONE)], 1
    ):
        u = P1 - r * (p[j][3] - p[i][3]) if j == 4 else L * (p[j][3] - p[i][3]) - P3
        w = P2 - s * (p[k][3] - p[i][3]) if k == 6 else R * (p[k][3] - p[i][3]) - P4
        H = (
            2 * (U1 * u + V1 * w + z * U * V)
            + U * U * (s if k == 6 else R)
            + V * V * (r if j == 4 else L)
        )
        yield (
            T * deriv(m, v, i)
            - (T * deriv(m1, v1, j) + T * deriv(m2, v2, k)) / 2
            + (H * T - W * (3 + T * (x + y + x * y) / E)) / S
        )


ct = Counter()


def walk(l, h, dep):
    need(dep <= 100 and all(u < v for u, v in zip(l, h)))
    if l[1] > h[0]:
        ct["transpose"] += 1
        return
    if sorted(h)[1] <= 2**-18:
        ct["corner"] += 1
        return
    if max(max(abs(a - x), abs(b - x)) for a, b, x in zip(l, h, cut)) < R:
        ct["local"] += 1
        return
    x = tuple(v - u for u, v in zip(l, h))
    if sorted(l)[1] > 0:
        f, t = P(l, h)
        if f < LOW:
            ct["direct"] += 1
            return
        if min(l) > 0:
            if max(x) < 0.02:
                cen = tuple((a + b) / 2 for a, b in zip(l, h))
                y = P(cen, cen)[0]
                z = sum(abs(g) * d for g, d in zip(der(t), x)) / (2 * t[7])
                if y + z < LOW:
                    ct["centered"] += 1
                    return

    i = max(range(3), key=lambda i: x[i] / (h[i] + 0.012) ** 0.6)
    if sorted(l)[1] == 0:
        i = max(range(3), key=lambda i: h[i] if l[i] == 0 else -1)
    j = (l[i] + h[i]) / 2
    need(j * (2**30) == int(j * (2**30)))
    walk(l, h[:i] + (j,) + h[i + 1 :], dep + 1)
    walk(l[:i] + (j,) + l[i + 1 :], h, dep + 1)


if __name__ == "__main__":
    walk((0, 0, 0), (1, 1, 1), 0)
    print("global leaves", sum(ct.values()), sorted(ct.items()))
