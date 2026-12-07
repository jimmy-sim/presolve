# Network-equality elimination

Network-equality elimination removes redundant linear equalities whose coefficients have a balanced incidence pattern. In a qualifying connected component, every participating variable occurs in exactly two selected equations with opposite coefficients, and the right-hand sides sum exactly to zero.

The rule removes a constraint row without changing variables, variable bounds, or objective data. It recognizes a restricted structural dependence rather than searching arbitrary linear combinations of equations.

## Example

Consider

\\[
x-y=0,\qquad y-z=0,\qquad z-x=0.
\\]

Each variable occurs twice with opposite coefficients. Adding the three equations gives \\(0=0\\), so any one follows from the other two. Presolve can remove one equation while preserving the full feasible set.

The same argument can apply to nonzero right-hand sides:

\\[
x-y=3,\qquad y-z=-1,\qquad z-x=-2.
\\]

Both the left-hand sides and the right-hand sides sum to zero. For example, the third equation is the negative sum of the first two.

If the third right-hand side were instead \\(-1\\), the equations would sum to \\(0=1\\). This rule leaves that unbalanced component unchanged; it does not itself return an infeasibility certificate. The separate [equality-dependency rule](./equality_dependencies.md) can investigate more general relations and contradictions.

## Structural criterion

Use the [shared linear-row notation](../problem_formulation.md). Let \\(B\\) be a connected group of selected equality rows \\(A_{i:}x=b_i\\). For each column appearing in those rows, the implementation requires exactly two nonzero entries within the selected subsystem, in distinct rows, with

\\[
A_{ij}=-A_{kj}.
\\]

The coefficients need not have magnitude one. Thinking of rows as nodes and columns as edges, each column contributes opposite amounts at its two endpoints. Therefore

\\[
\sum_{i\in B}A_{i:}=0.
\\]

If also \\(\sum_{i\in B}b_i=0\\), any chosen row \\(r\in B\\) satisfies

\\[
A_{r:}=-\sum_{i\in B, i\ne r}A_{i:},
\qquad
b_r=-\sum_{i\in B, i\ne r}b_i.
\\]

Its equation is implied by the others. In exact arithmetic, removing it preserves all feasible variable vectors, objective values, and optimal solutions.

A column occurring only once, more than twice, or with non-opposite coefficients invalidates the connected component touched by that column. Occurrences in inequalities, cone rows, or other rows outside the selected subsystem do not count toward this test and remain unchanged.

## Search order and numerical checks

The pass first searches the nonempty linear equalities whose right-hand sides are exactly zero. Searching this homogeneous subsystem separately can find a relation that would be obscured by additional occurrences in nonzero-right-hand-side equations.

If the original eligible rows include both positive and negative right-hand sides, a second search considers all remaining eligible equalities, including any zero-right-hand-side rows. Both signs are necessary for a zero sum containing nonzero terms. Without both signs, only the homogeneous search is needed.

Within each search, a union-find structure forms components from qualifying two-row columns and marks components invalid when an incidence check fails. From each valid balanced component of at least two rows, the code removes one row with the largest nonzero count. Ties prefer the smallest row index.

Coefficient cancellation uses direct equality, without a tolerance. For nonzero right-hand sides, every addition in the accumulated sum must pass an exactness check and the final sum must be exactly zero. A rounded final zero alone is insufficient. For example, sequential floating-point addition can round the sum of \\(10^{16},1,-10^{16}\\) to zero even though its exact value is one; that does not justify removal.

These arithmetic checks are conservative and can also skip a truly balanced relation if an intermediate addition is not exactly representable. Failure to find a relation does not prove independence. An unbalanced or uncertain component is skipped rather than relaxed or declared infeasible by this rule.

## Recovery

No primal variable needs reconstruction. During reverse postsolve, the removed equality's multiplier is set to zero and the surviving row multipliers remain as recovered from the reduced problem. Equality multipliers have no sign restriction, so this is a valid representation under the [shared stationarity convention](../problem_formulation.md#recovery-and-optimality).

Forward warm-start mapping transfers a removed row's multiplier to its proof rows. For the relation above, each surviving component row receives

\\[
y_i^{\prime}=y_i-y_r\quad(i\in B, i\ne r),
\qquad y_r^{\prime}=0.
\\]

The coefficient and right-hand-side identities preserve the stationarity contribution and equality dual objective in exact arithmetic. Reverse recovery need not reproduce the original choice of multipliers, which may be nonunique. Earlier reductions still undergo their ordinary postsolve recovery.

## Configuration and scheduling

`rules.network_equalities` defaults to `true` and remains enabled in the aggressive preset. Only linear equality rows enter the relation; quadratic objective terms and other cone constraints elsewhere in the problem do not by themselves exclude the search.

The rule runs once among the final passes, after dual propagation and before convex dominance, when enabled and the preceding stages have not exhausted the soft time budget. Successful removals trigger local cleanup and equality substitutions without restarting the full exploration cycle.

This family has no separate configurable work allowance, row-length limit, or basis-size limit. Periodic deadline checks can stop scanning or leave later components unprocessed. Accepted removals remain valid even if the search ends early.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
