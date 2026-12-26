# Development record

26 December 2026. The technical excerpts in actions.jsonl form a partial record.

1. Read the homogeneous observation near Eq. (25) in Abiuso et al. and compare it with dimension bounds and more general k-local probes.
2. Optimize open paths using conditional entropy and conditional variance recursions. Their bulk suggested a repeating distribution. Also optimize small periodic problems by direct configuration sums.
3. Express the bulk calculation in terms of a single two-state table. Normalize the matrices to have norm one and matching singular vectors at the working temperature. Contact through the first derivative yields a bound on the curvature.
4. Check the single-edge variational formula by a direct singular value derivative. Find a symmetric maximizer. Handle cells approaching zero separately, then use interval arithmetic in the three remaining ratios. Replace slow direct subdivision near the optimum with a centered derivative estimate and a local Hessian calculation.
5. Compute the trace correction from the other eigenvalue. When closure may be rare, bound the number of transition failures and use a tail estimate on the surprise of the configuration. For large competing probes the edge tables must lie near the same maximum after consistent relabeling.
6. Symmetrize the curvature bound in the resulting region of strict concavity. Identify an exponentially small positive correction at large sizes.
7. Design the three homogeneous sectors to include arbitrarily strong ferromagnetic and antiferromagnetic couplings. Test the sector multiplicities by spin enumeration, bound reference values, and reject false inputs.
