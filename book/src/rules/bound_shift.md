# Bound shifting

Bound shifting replaces a one-sided linear inequality containing two variables with a bound at zero on a transformed variable. It keeps both variables, changes one coordinate, and removes the constraint row when the original variable bounds and numerical checks permit.

Unlike [equality substitution](./doubleton_equalities.md), it does not eliminate a variable. The coordinate change is invertible: postsolve can reconstruct the original variable from the transformed pair.

## Example

Suppose the problem contains

\\[
x+y\le5,\qquad x\le10,\qquad 0\le y\le3,
\\]

with no lower bound on \\(x\\). Define

\\[
w=x+y-5,\qquad x=w-y+5.
\\]

The inequality becomes \\(w\le0\\). The original upper bound \\(x\le10\\) is already guaranteed: \\(w\le0\\) and \\(y\ge0\\) imply \\(x=w-y+5\le5\\). Thus the new bound captures the row without needing a separate constraint for the old bound.

Substitute the expression for \\(x\\) into the rest of the problem. An objective \\(-2x+y\\) becomes

\\[
-2w+3y-10,
\\]

and another row \\(x+2y\le8\\) becomes \\(w+y\le3\\). The implementation reuses the original coordinate's index for \\(w\\); it does not append a variable.

If the original upper bound were \\(x\le4\\), the inequality and the stated bounds on \\(y\\) would not guarantee it. This pivot would be rejected. A finite lower bound on \\(x\\) also rejects this upper-bound transformation, since it would introduce an additional restriction coupling \\(w\\) and \\(y\\). The other variable can still be considered as an alternative pivot.

## Mathematical formulation

Write the selected row, with exactly one finite side, using its finite endpoint \\(b\\) and nonzero coefficients \\(a,q\\). Its expression is \\(a x_k+q x_j\\). Set

\\[
\delta=b/a,\qquad s=-q/a,
\qquad w=x_k-\delta-sx_j.
\\]

The inverse is

\\[
x_k=w+\delta+sx_j.
\\]

The row expression becomes \\(a w+b\\). A lower row side gives \\(a w\ge0\\); an upper row side gives \\(a w\le0\\). Dividing by \\(a\\), with the appropriate sign reversal, yields either \\(w\ge0\\) or \\(w\le0\\).

### Preserve the original variable bounds

If the normalized row is \\(x_k\ge\delta+sx_j\\), the new coordinate has \\(w\ge0\\). The original upper bound on \\(x_k\\) must be absent. Any finite original lower bound must satisfy

\\[
\min_{L_j\le t\le U_j}(\delta+st)\ge L_k.
\\]

If the normalized row is \\(x_k\le\delta+sx_j\\), the new coordinate has \\(w\le0\\). The original lower bound must be absent, and any finite original upper bound must satisfy

\\[
\max_{L_j\le t\le U_j}(\delta+st)\le U_k.
\\]

The code selects the appropriate endpoint of the other variable's interval from the slope sign. These checks use the current bounds and the selected row itself, so dropping that row and changing coordinates does not lose a necessary explicit bound.

### Transform the remaining data

The pivot variable must have no quadratic participation, including cross terms. Its linear objective term becomes

\\[
c_kx_k=c_kw+c_k\delta+c_ksx_j.
\\]

The coefficient of the new coordinate remains \\(c_k\\), the coefficient of \\(x_j\\) gains \\(c_ks\\), and the objective constant gains \\(c_k\delta\\). The Hessian is unchanged; the other variable may still participate in the quadratic objective.

For another linear row \\(r\\), substitution gives

\\[
\ell_r-A_{rk}\delta
\le A_{rk}w+(A_{rj}+A_{rk}s)x_j
+\sum_{t\ne k,j}A_{rt}x_t
\le u_r-A_{rk}\delta.
\\]

Only rows containing the pivot need updates. Every such row must be linear; an incident cone row rejects that pivot. All other variable bounds remain unchanged.

In exact arithmetic, the invertible coordinate change and bound checks give a one-to-one correspondence between original and reduced feasible points, with equal objective values. Feasibility, optimal solutions, and improving recession directions are preserved.

## Applicability and numerical safeguards

The pass scans one-sided linear rows with exactly two nonzeros and tries the shorter pivot column first. Equalities and ranged rows are excluded. A rejected pivot can be followed by an attempt using the other variable.

The offset and slope must be finite. Multiplying them back by the pivot must reproduce the finite row endpoint and the negated other coefficient exactly in floating-point arithmetic. The slope magnitude and its reciprocal must fit the configured ratio limit. These are numerical checks, rather than symbolic real-arithmetic proofs.

Updates reject nonfinite objective or constraint data and products of nonzero factors that underflow to zero. A nonzero updated constraint coefficient is rejected if its magnitude is smaller than \\(10^{-12}\\) times the larger contributing term; exact cancellation to zero is allowed. Fill counts newly introduced constraint entries in the other variable's column.

All affected rows and objective changes are checked before the transformation is applied. A rejected attempt leaves the mathematical problem unchanged and does not establish infeasibility. Search limits can leave valid transformations undiscovered.

## Recovery

Postsolve restores \\(x_k=w+\delta+sx_j\\), reversing successive transformations in reverse order. For a recession direction, the offset is omitted, giving \\(d_k=d_w+sd_j\\).

Using the [signed multiplier convention](../problem_formulation.md#recovery-and-optimality), the transformed coordinate's bound multiplier transfers to the removed row by division by \\(a\\). The original pivot variable's bound multiplier is set to zero, since that bound was absent or implied. Earlier reductions then undergo their ordinary recovery.

## Configuration and scheduling

`rules.bound_shift` defaults to `false` and is also disabled in the aggressive preset unless explicitly enabled. The pass runs once among the final stages, after the final implied-free equality pass and before dual propagation, when enabled and time remains. Successful shifts trigger local cleanup and equality substitutions without restarting the full exploration cycle.

The separate `bound_shift` settings have these defaults:

| Field | Default | Meaning |
| --- | --- | --- |
| `max_fill` | `64` | Maximum newly introduced constraint coefficients per transformation. |
| `max_column_length` | `64` | Maximum number of rows containing the pivot variable. |
| `max_ratio` | `1e4` | Bound on the slope magnitude and its reciprocal. |
| `work_limit` | `WorkLimit::Default` | Allowance of 64 times the current constraint nonzero count. |

A nonfinite `max_ratio` or a value below one disables the pass. The work allowance covers row visits and estimated transformation work; deadline checks can stop scanning or reject an unfinished attempt. These limits are independent of the shared equality-substitution fill controls.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
