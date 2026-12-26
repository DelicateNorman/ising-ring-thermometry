# Optimal thermometry on an Ising ring

Can a spatially varying Ising ring at a fixed temperature ever have a larger heat capacity than every homogeneous ring of the same size? The [note](proof.pdf) proposes exact homogeneous optimality for all sufficiently large ring sizes and a limiting heat capacity per spin with an exponentially small size correction. We leave the comparison at every size open.

![Homogeneous small rings and sign of the finite-size correction](rings.png)

## Reproduce

From this directory use

```sh
sh run.sh > results.txt
diff -u output.txt results.txt
```

Tested on Python 3.12.3 with python-flint 0.9.0 and mpmath 1.3.0. Final ball printing or branch counts can vary across systems. The inequalities are enforced in code.

- [local.py](local.py) computes a Hessian enclosure on 4,096 boxes, a central value, physical parameters and the sign change at sizes 57 and 58 for the limiting design.
- [global_box.py](global_box.py) checks the remaining three-dimensional optimization by subdivision in ratio coordinates, using the analytical bound in Section 5 for the extreme corners.
- [ring.py](ring.py) encloses nine [homogeneous examples](benchmarks.json). Each row contains the size, field weight, bond weight and upper threshold per spin. It bounds all homogeneous fields and couplings of either sign, including infinite-strength limits, using the three sectors of Section 12.
- [direct.py](direct.py) checks the curvature by differentiating a different formula, and compares transfer products with direct enumeration on uniform and nonuniform rings. [controls.py](controls.py) challenges the checker with 41 malformed or incorrect records.
- [figure.py](figure.py) makes the figure using NumPy 2.5.5 and Matplotlib 3.11.2. Compile [proof.tex](proof.tex) using latexmk and TeX Live including newtx.

## Test a proposed disproof

Run `python3 -B ring.py candidate.json`. Use a JSON list [x, y, t]. The first two entries are lists of length n ≥ 3 containing positive rational strings for exp(−2hᵢ) and exp(−2Jᵢ), with Jᵢ on the edge from site i to site i+1. The last entry is a positive rational string for a threshold per spin.

Success requires the candidate heat capacity per spin to exceed the threshold and every uniform probe to fall strictly below it. No such witness is known here. A failed check is inconclusive. Computation can grow with n and the closeness of the requested inequality. The numerical upper bound works with 128-bit balls and dyadic subdivision on a grid of denominator 2^48. Strict inequalities beyond those resolutions may require higher precision or a different certificate.

See [audit](audit.md), [development record](log.md) and [selected actions](actions.jsonl).
## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, computation, verification, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
