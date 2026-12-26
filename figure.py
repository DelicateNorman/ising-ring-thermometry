import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import json
from local import physical
from ring import parse

blue, teal, rose, gold = "#244464", "#008575", "#b44131", "#b97801"
plt.rcParams.update(
    {
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": blue,
        "axes.edgecolor": "#9db3bf",
        "text.color": blue,
        "xtick.color": blue,
        "ytick.color": blue,
        "legend.frameon": False,
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 3.6), layout="constrained")
M, p, B, D = map(float, physical())
for n, x, y, h in json.load(open("benchmarks.json")):
    v = float(parse([[x] * n, [y] * n, h])[1]) / n
    ax.plot(n, v, "o", color=teal, ms=6)
ax.axhline(M, color=blue, lw=1.4, ls="--")
ax.text(3, M - 0.012, "Limit  0.696288…", color=blue)
ax.set(
    xlabel="Spin count",
    ylabel="Heat capacity per spin",
    xticks=[3, 5, 7, 9, 11],
    ylim=(0.55, 0.708),
)
ax.set_title(
    "A    Optimizing uniform probes", loc="left", fontweight="bold", fontsize=12
)
n = np.arange(43, 73)
v = n * B**2 + (1 + p**n) * (D - 2 * M)
bx.axhline(0, color=blue, lw=1.3)
bx.scatter(n, v, c=[teal if val > 0 else rose for val in v], s=24)
bx.set(
    xlabel="Spin count",
    ylabel="Scaled excess over the limit",
    xticks=[44, 51, 58, 65, 72],
)
bx.annotate(
    "First positive at 58",
    (58, v[15]),
    (48, 0.24),
    arrowprops=dict(arrowstyle="->", color=blue),
)
bx.set_title(
    "B    Fixing the limiting parameters", loc="left", fontweight="bold", fontsize=12
)
fig.savefig("rings.png", dpi=200)
