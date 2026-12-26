# Checks and limitations

## Model and scope

The source of the homogeneous candidate is the numerical observation by Abiuso and coauthors following Eq. (25) of arXiv:2211.01934v2. We ask for an exact equality of two suprema at every size. Every spin is binary and all terms in the Hamiltonian commute. The coupling graph is a simple cycle including the triangle. Infinite couplings are allowed as limits in the suprema. We impose no bounds on field or coupling signs.

## Analytical checks

- The stochastic tables correspond to the periodic continuation of the chain. The finite-ring weight must still be divided by the trace. When q is zero some factor remains rank one under elementwise powers, so the potentially singular determinant derivatives can be avoided.
- The residual correction to each local entropy variance contains a positive cross term 2ρD₁D₂ with the sign of ρ. The square of a binary entropy is bounded by 2x and by 4x^(3/2) for 0 ≤ x ≤ 1. Both estimates are needed near two-cell supports.
- A large negative product of determinant signs can suppress the closure probability. Bounding entry surprises one at a time could retain a spurious dependence on the smallest transition. Counting paths instead bounds the second moment of the excess surprise uniformly.
- The local symmetrization is applied in the product of independent ratio coordinates, where interpolants need not describe compatible edge laws. Only the final identical symmetric choice is used as an attainable configuration. The leading correction to the optimized value is the same as for fixed limiting parameters.
- Before finalization, a second agent checked the norm perturbation, extreme boundaries, loop terms, symmetrization and the three sectors. It compared the curvature on 105 tables by a separate 80-digit calculation with discrepancy below 3.1e−69. Tests of 200 gradient boxes and 20 Hessian boxes using conditional entropy projections agreed with the enclosures.

## Numerical and interval checks

- The three-ratio subdivision uses 139,145 leaves. It bounds all points outside a cube around the putative maximum after sorting. Direct upper bounds are used near zero entries, and all centered tests requiring logarithmic derivatives are confined to strictly positive boxes. Split endpoints use at most 30 fractional bits so sums and midpoints for these tests are exact in binary64. The overlap of closed children prevents gaps.
- The 4,096 local boxes independently evaluate directional second derivatives with Taylor series. Each satisfies the same strict Gershgorin test. The enclosure of the stationary point follows from this test together with the small gradient and the boundary margin.
- Exploratory multistart optimizations at sizes 3 through 11 found no strict improvement. Floating-point searches have no global implication. The rigorous finite brackets enclose only homogeneous optima. Direct spin sums check 36 specific heat capacities. The extra singular-norm checks include rank-one and nearly diagonal cases.
- The counterexample mode has no known positive example. Its two ingredients are separately exercised by the homogeneous upper and candidate lower computations. False near-optimal claims, false thresholds, invalid rational numbers and incomplete lists are included in the controls. Ball arithmetic cannot replace review of the analytical reduction. The asymptotic result supplies no explicit cutoff size.
