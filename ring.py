"""Compare one inhomogeneous ring to all homogeneous couplings of either sign."""

from local import A, Jet, need
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
from pathlib import Path
import sys, json


def positive(s):
    need(type(s) is str)
    a = Q(s)
    need(a > 0)
    return A(a.numerator) / a.denominator


def transfer(fields, bonds):
    def power(z):
        u = z.log()
        return Jet([z, z * u, z * u * u / 2])

    a, b, c, d = Jet([1]), Jet([]), Jet([]), Jet([1])
    for h, j in zip(fields, bonds):
        x = power(h)
        y = power(j)
        a, b, c, d = a + b * x * y, a * y + b * x, c + d * x * y, c * y + d * x
    return 2 * (a + d).log()[2]


def parse(row):
    need(type(row) is list and len(row) == 3)
    x, y, t = row
    need(type(x) is list and type(y) is list and len(x) == len(y) >= 3)
    return len(x), transfer(list(map(positive, x)), list(map(positive, y))), positive(t)


def spectrum(n, sector):
    m = n // 2
    S = [(0, 0, 1), (n, 0, 1)]
    for k in range(1, n):
        for r in range(1, min(k, n - k) + 1):
            a = n * comb(k - 1, r - 1) * comb(n - k - 1, r - 1)
            need(a % r == 0)
            S.append((k, r, a // r))
    need(sum(c for _, _, c in S) == 2**n)
    return [([(k, r), (k, k - r), (k - r, m - r)][sector], a) for k, r, a in S]


@lru_cache(None)
def log_coord(x):
    return (A(x) / 2**48).log()


def test(S, cap, x, X, y, Y):
    # [x,X] and [y,Y] are scaled by 2^48
    u = log_coord((x + X) // 2)
    v = log_coord((y + Y) // 2)
    L = [(a * u + b * v, a, b, c) for (a, b), c in S]
    P = [(w, w.exp() * c, a, b) for w, a, b, c in L]
    z = sum(p for w, p, a, b in P)
    mu = sum(w * p for w, p, a, b in P) / z
    mid = sum(p * ((w - mu) ** 2 - cap) for w, p, a, b in P)
    need(not mid > 0)
    if x > 0 and y > 0 and X <= 2 * x and Y <= 2 * y:
        dx = max_up(log_coord(X) - u, u - log_coord(x))
        dy = max_up(log_coord(Y) - v, v - log_coord(y))
        gx = gy = Q2 = A(0)
        for w, p, a, b in P:
            d = w - mu
            s = p * (d * d + 2 * d - cap)
            gx += a * s
            gy += b * s
            h = a * dx + b * dy
            t = d + A(0, h.upper())
            second = t * t + 4 * t + 2 - cap
            Q2 += p * h.exp() * abs(second) * h * h
        if mid + abs(gx) * dx + abs(gy) * dy + Q2 / 2 < 0:
            return True
    # Bound each summand on the entire interval including zero.
    t = mu - 1 - (1 + cap).sqrt()
    high = t.exp() * 2 * (mu - t)

    def f(w):
        return w.exp() * ((w - mu) ** 2 - cap)

    ans = A(0)
    for (a, b), c in S:
        lo = (
            None
            if (not x and a) or (not y and b)
            else ((a * log_coord(x) if a else A(0)) + (b * log_coord(y) if b else A(0)))
        )
        hi = a * log_coord(X) + b * log_coord(Y)
        r = max_up(A(0) if lo is None else f(lo), f(hi))
        if not (hi < t or (lo is not None and t < lo)):
            r = max_up(r, high)
        ans += c * r
    return ans < 0


def max_up(a, b):
    return max(a.upper(), b.upper())


def upper(n, threshold):
    def check(S, x, X, y, Y):
        need(X - x >= 2 and Y - y >= 2)
        if test(S, threshold, x, X, y, Y):
            return 1
        if X - x >= Y - y:
            j = (x + X) // 2
            return check(S, x, j, y, Y) + check(S, j, X, y, Y)
        j = (y + Y) // 2
        return check(S, x, X, y, j) + check(S, x, X, j, Y)

    return [check(spectrum(n, i), 0, 2**48, 0, 2**48) for i in range(3)]


def witness(row):
    n, v, t = parse(row)
    need(v > n * t)
    return upper(n, n * t)


if __name__ == "__main__":
    need(len(sys.argv) in (1,2))
    if len(sys.argv) == 2:
        print(
            "strict improvement, leaves",
            witness(json.loads(Path(sys.argv[1]).read_text())),
        )
    else:
        for n, x, y, h in json.loads(Path("benchmarks.json").read_text()):
            need(type(n) is int and n >= 3)
            _, v, t = parse([[x] * n, [y] * n, h])
            need(v / n < t and t - v / n < A("0.000001"))
            print("uniform", n, (v / n).str(12), "leaves", upper(n, n * t), flush=True)
