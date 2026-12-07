# Cone simplification

Cone simplification replaces recognized cone constraints by simpler linear constraints, smaller cones, or projected coordinates. It also checks constant cone blocks for membership or a separating infeasibility witness. The supported reductions preserve the objective and include recovery mappings for primal variables, cone slacks, and dual multipliers.

The family uses the [shared cone convention](../problem_formulation.md#cone-constraints):

\\[
Gx+s=h,\qquad s\in K.
\\]

Each cone coordinate is the affine slack expression \\(s_i=h_i-G_{i:}x\\). An identically zero coordinate has no matrix coefficients and a right-hand side exactly equal to zero. A value merely close to zero, or zero at one particular point, does not meet this structural test.

## Simple cones become linear rows

A zero-cone block requires \\(s=0\\), so its rows become linear equalities \\(Gx=h\\). A nonnegative-cone block requires \\(s\ge0\\), so its rows become linear upper inequalities \\(Gx\le h\\).

These conversions keep the primal variables and objective unchanged and expose rows to ordinary cleanup, such as [singleton-row elimination](./singleton_rows.md). Original cone slacks are reconstructed during postsolve from their saved affine expressions.

## Constant cone blocks

When every row in a block has no coefficients, its slack is the constant vector \\(h\\). The geometry classifier has three possible conclusions:

- Membership is established: the satisfied block can be removed.
- A separating dual witness passes its margin check: return an infeasibility certificate.
- Classification is uncertain: do not delete the block on the strength of this membership test. The structural cases below can still apply.

For a second-order cone, for example, \\(h=(2,1)\\) satisfies \\(2\ge|1|\\). In contrast, \\(h=(1,2)\\) is outside, with dual-cone witness \\(w=(1,-1)\\) giving \\(w^Th=-1\\).

The constant-block classifier covers the zero, nonnegative, second-order, rotated second-order, positive-semidefinite, exponential, and power cones. Caller-defined opaque blocks are skipped entirely because their geometry is unavailable. Variable-dependent exponential and power blocks have no further structural reduction in this family.

## Second-order cones

A second-order cone has a head \\(t\\) and tail \\(u\\), with

\\[
t\ge\lVert u\rVert_2.
\\]

Here the coordinates denote slack expressions, not necessarily individual primal variables.

### Zero coordinates and small dimensions

An identically zero tail coordinate contributes nothing to the norm and can be removed. After shrinking the tail:

- With no tail coordinates, only \\(t\ge0\\) remains, a linear inequality.
- With one tail coordinate \\(u\\), the condition is \\(t\ge|u|\\), equivalent to \\(t+u\ge0\\) and \\(t-u\ge0\\).

For slack rows \\(t=h_0-G_{0:}x\\) and \\(u=h_1-G_{1:}x\\), the latter conversion produces

\\[
(G_{0:}+G_{1:})x\le h_0+h_1,
\qquad (G_{0:}-G_{1:})x\le h_0-h_1.
\\]

If the head is identically zero, the norm condition forces every tail coordinate to zero. The code deletes the zero head and converts the tail rows to linear equalities. It also has a separate infeasibility check when a constant head is less than \\(-\varepsilon\\), where \\(\varepsilon\\) is `numerics.feasibility`.

### Compress free tail directions

A specialized projection can combine tail variables that affect the rest of the model only through one shared linear row. Each candidate tail coordinate must:

- Have zero right-hand side and exactly one coefficient of magnitude one.
- Use a free variable with zero linear cost and no quadratic participation.
- Have that variable appear in exactly two constraint rows: this cone coordinate and one external linear row.

At least two eligible variables must share the same external row. If their external coefficients are \\(a_j\\), set

\\[
\eta=\sqrt{\sum_j a_j^2},\qquad v_j=a_j/\eta.
\\]

The external contribution becomes \\(\eta q\\), and the group of cone-tail coordinates is replaced by one coordinate \\(q\\). Signs from the unit cone coefficients are retained in the slack and dual mappings.

For example, consider free \\(u,v\\), with no objective terms, occurring only in

\\[
\sqrt{u^2+v^2}\le t,
\qquad 3u+4v\ge5.
\\]

The group can be replaced by

\\[
|q|\le t,\qquad 5q\ge5.
\\]

Postsolve chooses \\(u=3q/5\\) and \\(v=4q/5\\). More generally it restores \\(x_j=v_jq\\). Conversely, projection uses \\(q=\sum_jv_jx_j\\); by the Cauchy-Schwarz inequality its magnitude does not exceed the original group's norm.

In exact arithmetic, projection preserves the external row contribution and cannot increase the cone-tail norm. Lifting preserves the projected norm and external contribution. The eliminated variables have no objective terms, so both directions preserve objective values. Recovery chooses a representative with zero components orthogonal to the external direction; it need not reproduce every original feasible point.

## Rotated second-order cones

The convention is

\\[
u\ge0,\qquad v\ge0,\qquad 2uv\ge\lVert z\rVert_2^2.
\\]

The code removes identically zero tail coordinates. If no tail remains, the condition reduces to the two linear inequalities \\(u\ge0\\) and \\(v\ge0\\). This branch does not implement the free-tail direction aggregation used for ordinary second-order cones.

## Positive-semidefinite cones

PSD coordinates use upper-triangular, column-major `svec` storage, with off-diagonal matrix entries scaled by \\(\sqrt2\\). This convention preserves the trace inner product and must also be respected during dual recovery.

### Structurally independent blocks

The pass connects matrix indices whenever their off-diagonal slack expression is not identically zero. Disconnected components identify independent principal blocks. A block-diagonal matrix is PSD exactly when each principal block is PSD, so the constraint can split into smaller PSD cones.

A one-index component becomes a linear nonnegativity condition on its diagonal expression. Off-block zero coordinates are removed. For example, a diagonal matrix with affine diagonal expressions \\(a,d\\) is PSD exactly when \\(a\ge0\\) and \\(d\ge0\\).

### The all-zero diagonal face

If every diagonal slack expression is identically zero, PSD membership forces every off-diagonal entry to zero as well. The implementation deletes the zero diagonal rows and converts the off-diagonal rows to linear equalities.

This case admits a finite dual lift: postsolve keeps the off-diagonal multipliers and completes the diagonal of the dual matrix to make it PSD. The code uses a diagonal-dominance construction.

The implementation does not generally remove partial zero-diagonal faces. Although some such primal restrictions can be expressed more simply, the corresponding reduced multipliers need not admit a finite lift to the original PSD dual constraint. Finite dual recovery is an eligibility requirement, not just primal feasible-set equivalence.

## Numerical safeguards

Structural zero tests and unit-coordinate tests use direct equality, not a feasibility tolerance. The numerical value of a small nonzero expression does not make it structurally removable.

For a constant-block separating witness, the classifier requires a finite dot product satisfying

\\[
w^Th<-\varepsilon\left(1+\sum_i|w_ih_i|\right).
\\]

A witness that fails the margin does not justify an infeasibility certificate from that classifier. Membership calculations use floating-point norms, logarithms, or matrix factorization as appropriate; they are not symbolic real-arithmetic proofs.

The two-dimensional SOC conversion rejects nonfinite combined coefficients or right-hand sides. Tail aggregation computes its norm with `hypot`, requires a finite normal norm, and rejects a normalized weight that underflows to zero. The norm and weights can still round. Exact-arithmetic equivalence statements describe the mathematical reductions; floating-point arithmetic can leave recovery residuals.

## Recovery and guarantees

Linear conversions, zero-tail removal, PSD block splitting, and the zero-face reductions preserve feasible original primal coordinates in exact arithmetic. SOC direction aggregation instead uses the projection and representative lift described above. All these reductions preserve objective values under their mappings and permit recovery of original optima when they exist.

Postsolve uses saved records to perform the required operations:

- Reconstruct removed or converted slack expressions as \\(h_i-G_{i:}x\\). For recession directions, omit the constant offset.
- Lift an aggregated SOC group's primal values, slack coordinates, and dual multipliers using the saved direction weights and unit-coordinate signs. The eliminated free variables have zero bound multipliers.
- Combine the two linear-inequality multipliers back into the original two-dimensional SOC dual vector.
- At a zero SOC head, choose a head dual coordinate equal to the Euclidean norm of the recovered tail dual coordinates.
- At the all-zero PSD diagonal face, complete the dual diagonal while accounting for the `svec` scaling.

The public cone multipliers use the [dual-cone stationarity convention](../problem_formulation.md#recovery-and-optimality); internal row-sign storage is converted by postsolve. Constant satisfied blocks can use zero dual multipliers. Earlier reductions are still reversed in the usual tape order. Warm-start and independent conic-slack mappings also use the saved aggregation data and need not preserve an original orthogonal component.

## Configuration and scheduling

`rules.cones` defaults to `true` and remains enabled in the aggressive preset. The pass processes a work queue of changed cone blocks during cleanup, before empty-column processing and again after empty-row processing. Repeated cleanup can expose further reductions, for example after [fixed-variable elimination](./fixed_variables.md).

This family has no separate configurable work allowance or structural-search size limit. Periodic deadline checks can defer a block or stop a tail-aggregation search; the overall time budget is soft. Unsupported or uncertain cases remain available to the solver or other applicable rules, and a skipped simplification does not establish infeasibility.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
