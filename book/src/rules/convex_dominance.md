# Convex-dominance elimination

Convex-dominance elimination fixes a nonnegative linear variable at zero when its contribution can be replaced by a cheaper convex mixture of other columns. The replacement preserves every constraint expression. The implementation searches a restricted one-dimensional family of column groups, then applies zero fixings only if their combined structural saving passes a threshold.

Unlike [dominated-column elimination](./dominated_columns.md), which transfers weight between a pair of variables, this rule can justify removing a column through a combination of two others. The candidate variables have no quadratic participation, but other variables in the problem may have quadratic objective terms.

## Example

Consider

\\[
\min\;x+3y+3z,
\qquad x+y+z=1,
\qquad x+2y+3z=2,
\qquad x,y,z\ge0,
\\]

with no explicit upper bounds on the variables. Their columns and costs are

| Variable | First-row coefficient | Second-row coefficient | Cost |
| --- | --- | --- | --- |
| \\(x\\) | 1 | 1 | 1 |
| \\(y\\) | 1 | 2 | 3 |
| \\(z\\) | 1 | 3 | 3 |

One unit of \\(y\\) contributes \\((1,2)\\) to the rows and costs \\(3\\). Half a unit of \\(x\\) plus half a unit of \\(z\\) has the same row contribution but costs only \\(2\\). Thus

\\[
(x,y,z)\longmapsto\left(x+\tfrac12y,\;0,\;z+\tfrac12y\right)
\\]

preserves both equalities and nonnegativity while decreasing the objective by \\(y\\). The receiving variables have no upper bounds to block the transfer.

Presolve can fix \\(y=0\\) and remove its column. For example, the feasible point \\((0,1,0)\\), with cost \\(3\\), becomes \\((\tfrac12,0,\tfrac12)\\), with cost \\(2\\). Postsolve restores \\(y=0\\), not the value from a particular original feasible point.

## Mathematical argument

Use the [shared problem notation](../problem_formulation.md). Suppose columns \\(u,v,k\\) have no quadratic terms and satisfy

\\[
A_{:k}=\lambda A_{:u}+(1-\lambda)A_{:v},
\qquad 0\le\lambda\le1.
\\]

Let all three variables have bounds \\([0,+\infty)\\). Their cost saving per unit of the target variable is

\\[
\Delta=c_k-\lambda c_u-(1-\lambda)c_v.
\\]

If \\(\Delta\ge0\\), replace its amount by

\\[
x_u^{\prime}=x_u+\lambda x_k,
\qquad x_v^{\prime}=x_v+(1-\lambda)x_k,
\qquad x_k^{\prime}=0.
\\]

The column identity preserves \\(Ax\\), so all row bounds remain satisfied regardless of whether a row is an equality or inequality. The receiving variables remain nonnegative and have unlimited upper capacity. The objective decreases by \\(\Delta x_k\\); quadratic terms are unchanged because none of these variables participates in them.

In exact arithmetic, fixing the target at zero preserves feasibility and the optimal value and permits recovery of an original optimum when one exists. It can discard other feasible points and their objective values. The same transfer maps feasible recession directions and changes their objective slope by \\(-\Delta d_k\\), where \\(d_k\ge0\\) is the target component of the original direction. The slope never worsens and improves strictly only when both \\(\Delta>0\\) and \\(d_k>0\\).

## Restricted search and lower hull

Every candidate must be live, have a nonempty constraint column, have bounds exactly \\([0,+\infty)\\), and have neither quadratic participation nor incident cone rows.

The pass groups candidates by a hash of their nonzero row support. A group must contain at least three columns. Direct comparison then requires identical support and exactly equal coefficients in every row except one common varying row. At least one coefficient must vary. Hash agreement alone never establishes eligibility.

For an eligible group, each column becomes a point \\((a_j,c_j)\\), where \\(a_j\\) is its coefficient in the varying row. All other row coefficients are identical across the group, so a convex mixture matching \\(a_j\\) also matches the full column.

The code sorts points by coefficient, then cost, then column index, and scans them to construct a conservative lower hull. A middle point strictly above the segment between two others represents a column whose contribution has a cheaper mixture. Such points are marked for zero fixing. Later hull updates can replace a witness by another mixture, so the retained columns still justify the staged removals.

Columns with an identical varying coefficient have identical full constraint columns. Within an eligible group, the first and cheapest is initially kept as the representative while later alternatives, including equal-cost duplicates, are marked for removal. A later hull update can remove that representative too if a cheaper mixture replaces it. A group whose columns are all identical has no varying row and is skipped by this pass.

The group restriction is conservative: a larger group that differs in multiple rows is skipped rather than searched for eligible subgroups. This is not an exhaustive search over arbitrary convex combinations of columns.

## Numerical safeguards

Non-varying coefficients must match exactly; no parallel tolerance is used. For distinct varying coefficients, the orientation test uses outward-rounded intervals for coefficient and cost differences and their products. A point is removed only when those intervals certify that it lies strictly above the segment in exact real arithmetic on the stored floating-point inputs.

Uncertain or overflowing orientation calculations do not justify removal. Collinear points are also retained by this test, even though a cost-neutral replacement may be mathematically valid. This strict test is separate from the identical-coefficient duplicate case, which permits equal costs.

No mixture coefficients are written into the model. Accepted targets are fixed at their existing zero lower bounds using the shared fixed-value transformation; the surviving objective coefficients, matrix coefficients, and row bounds are unchanged by these zero fixings.

## Batch threshold and scheduling

The pass stages all proposed removals before applying any fixings. Let \\(N\\) be the current constraint-plus-Hessian nonzero count and \\(D\\) the total constraint entries in the proposed columns. Candidates have no Hessian entries, so they introduce no fill and their projected saving is exactly \\(D\\).

The batch is accepted only when

\\[
N>0,\qquad D>\theta N,
\\]

where `convex_dominance.minimum_reduction` supplies \\(\theta\\). Its default is `0.05`, requiring strictly more than a 5% reduction. Values are clamped to \\([0,1]\\); NaN uses `0.05`. The aggressive preset sets it to zero, accepting any nonempty saving. This gate is independent of `Settings::progress` and does not guarantee a solver speedup.

`rules.convex_dominance` defaults to `true` and remains enabled in the aggressive preset. It runs once among the final passes, after network equalities and before the optional final parallel-row scan. Successful fixings trigger cleanup.

Deadline checks can abandon the staged plan before application. An accepted batch is applied as a soft-budget transaction without interrupting between fixings. There is no separate configurable work allowance for this rule. A skipped group or batch does not establish infeasibility or prove that no useful dominance relation exists.

## Recovery

Postsolve restores each eliminated variable at zero and reconstructs its signed bound multiplier from stationarity, as in [fixed-variable recovery](./fixed_variables.md#recovery). It does not reconstruct an original positive amount or reverse the hypothetical mixture transfer.

For a target justified by two retained columns, its bound multiplier equals the same convex mixture of their bound multipliers plus the cost saving \\(\Delta\\). At an exact reduced optimum these quantities are nonnegative, giving the sign required for the target's zero lower bound. Earlier reductions are reversed during ordinary postsolve recovery.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
