"""Floating-point checks separate from the rigorous comparison."""

from ring import parse, spectrum
from local import A, value, need
from itertools import product
from random import Random
from mpmath import mp as m
from pathlib import Path
import json

m.dps = 85
rng = Random(128)


def edge(b, c, d):
    w = [
        1 / m.sqrt((1 + b) * (1 + c)),
        b / m.sqrt((1 + b) * (b + d)),
        c / m.sqrt((c + d) * (1 + c)),
        d / m.sqrt((c + d) * (b + d)),
    ]

    def lognorm(t):
        f, g, h, j = [x**t for x in w]
        s = f * f + g * g + h * h + j * j
        return m.log((s + m.sqrt(s * s - 4 * (f * j - g * h) ** 2)) / 2) / 2

    return m.diff(lognorm, 1, 2)


def check(row):
    n, C, t = parse(row)
    x = [m.mpf(z) for z in row[0]]
    y = [m.mpf(z) for z in row[1]]
    weights = []
    counts = [{} for _ in range(3)]
    for s in product((0, 1), repeat=n):
        k = sum(s)
        r = sum(s[i] != s[(i + 1) % n] for i in range(n)) // 2
        for j, p in enumerate([(k, r), (k, k - r), (k - r, n // 2 - r)]):
            counts[j][p] = counts[j].get(p, 0) + 1
        weights.append(
            m.fprod(
                (x[i] if s[i] else 1) * (y[i] if s[i] != s[(i + 1) % n] else 1)
                for i in range(n)
            )
        )
    for j in range(3):
        need(counts[j] == dict(spectrum(n, j)))
    Z = m.fsum(weights)
    mean = m.fsum(w * m.log(w) for w in weights) / Z
    v = m.fsum(w * (m.log(w) - mean) ** 2 for w in weights) / Z
    need(abs(C - A(m.nstr(v, 60))) < A("1e-28"))


if __name__ == "__main__":
    for i in range(64):
        vals = [str(rng.randrange(1, 1000000) / 1e6) for _ in range(3)]
        if i == 0:
            vals = ["0.1", "0.4", "0.04"]
        if i == 1:
            vals = ["1e-4", "1e-5", "0.83"]
        v = edge(*map(m.mpf, vals))
        u = value(*map(A, vals))
        need(abs(u - A(m.nstr(v, 60))) < A("1e-25"))
    print("64 singular-norm comparisons")
    for n, x, y, h in json.load(open("benchmarks.json")):
        check([[x] * n, [y] * n, h])
        for j in range(3):
            check(
                [[str(rng.randint(1, 180) / 50) for _ in range(n)] for i in range(2)]
                + ["1"]
            )
    print("36 spin enumerations, all three multiplicity tables")
