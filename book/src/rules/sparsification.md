# Sparsification

Sparsification cancels shared coefficients between linear rows to make constraints sparser. An equality can be subtracted from other rows directly. An inequality or ranged reference instead introduces an activity variable, allowing equivalent cancellation while preserving the reference's interval restriction.

The objective is unchanged on original variables. The pass uses overlap heuristics, numerical checks, and a positive saving estimate for the packed linear representation; it does not guarantee fewer variables or rows, or a solver speedup.

## Equality example

Let

\\[
S=x_1+\cdots+x_{12}.
\\]

Suppose the problem contains \\(S=12\\) and \\(2S+z\le29\\). Subtracting twice the equality from the target gives

\\[
z\le5.
\\]

The reference equality remains, while the target row shrinks from thirteen coefficients to one. Together the rewritten rows have exactly the same restriction on the original variables in exact arithmetic. This example uses twelve shared terms because the implementation only considers reference rows with at least ten nonzeros.

## Equality-reference formulation

Use the [shared linear-row notation](../problem_formulation.md). Given a reference equality \\(a_r^Tx=b_r\\) and target row \\(\ell_i\le a_i^Tx\le u_i\\), choose a cancellation ratio \\(\alpha_i\\) and replace the target with

\\[
\ell_i-\alpha_i b_r
\le (a_i-\alpha_i a_r)^Tx
\le u_i-\alpha_i b_r.
\\]

Keeping the reference equality makes this row replacement reversible in exact arithmetic. Negative ratios are allowed: subtracting a known equality does not require an inequality sign reversal. Necessary finite target bounds must remain finite after the shift; absent sides remain absent.

The pass can apply different ratios to several targets sharing the same reference. It preserves the original variables, their bounds, the objective, and all cone rows. A target may become an empty or singleton row for later cleanup.

## Inequality references and activity variables

Subtracting an inequality as though it were an equality would not generally preserve the problem. For a reference

\\[
\ell_r\le a_r^Tx\le u_r,
\\]

introduce a new variable \\(t\\) and replace the reference by

\\[
a_r^Tx-t=0,\qquad \ell_r\le t\le u_r.
\\]

The target becomes

\\[
\ell_i\le (a_i-\alpha_i a_r)^Tx+\alpha_i t\le u_i.
\\]

Its bounds are unchanged in this case. The activity variable has zero objective cost and no quadratic terms. Existing quadratic coefficients are unchanged; its new Hessian row and column are zero.

For example, with \\(0\le S\le12\\) and \\(2S+z\le29\\), introduce \\(t=S\\). The target becomes \\(2t+z\le29\\), while \\(S-t=0\\) and \\(0\le t\le12\\) preserve the reference restriction.

Every original feasible point has the unique feasible extension \\(t=a_r^Tx\\). Dropping the auxiliary coordinate from a feasible extended point recovers an original feasible point with the same objective. Multiple accepted groups can introduce multiple activity variables.

## Candidate search and acceptance

Only linear reference rows with at least ten nonzero coefficients and at least one finite side are considered. When auxiliary variables are disabled, the reference must be an equality. The reference's smallest coefficient magnitude must be at least \\(10^{-13}\\).

The search visits rows sharing columns with the reference. It uses coefficient ratios and an overlap count to propose a cancellation; it does not exhaustively try every ratio or row pair. Targets must also be linear. References and targets may involve variables with quadratic objective terms because the transformation changes constraints without changing those variable coordinates.

The overlap test uses the reference length, including a prospective activity coefficient when applicable. It requires many nearly matching ratios before constructing a full replacement. Approximate ratio agreement proposes work; it does not itself authorize dropping unmatched coefficients.

Every accepted target must have strictly fewer stored coefficients after cancellation, including its activity coefficient if one is added. Changes for a reference group are prepared together, and the group must also have positive net saving under the packed-entry estimate below. An unsuccessful group does not partially rewrite its rows or establish infeasibility.

### Account for the auxiliary overhead

The saving estimate counts an equality once and a nonequality row once for each finite side, reflecting its expanded linear representation. It weights each target's coefficient reduction by that side count.

For an inequality reference, it also accounts for replacing the original row by the activity equality and the new variable's bound entries. This can reject a cancellation that makes individual targets shorter but fails to repay the auxiliary overhead.

In the twelve-term ranged example, the original reference contributes 24 packed coefficients and the target contributes 13, totaling 37. After transformation, the activity equality contributes 13, the target contributes two, and the activity bounds contribute two, totaling 17. The estimated saving is positive. This metric is distinct from the outer scheduler's constraint-plus-Hessian nonzero progress measure.

## Numerical safeguards

The ratio search has magnitude and closeness screens. The full subtraction checks all resulting coefficients. Nonfinite values reject a target, as does a nonzero result smaller than \\(10^{-10}\\) times the larger contributing term. Computed zeros are allowed; small nonzero coefficients are not simply rounded away.

The largest resulting coefficient may not exceed ten times the largest original target coefficient. An added activity coefficient has the same magnitude-growth cap. Equality-reference bound shifts must also pass the shared finite-data checks.

These safeguards use floating-point subtraction and comparisons, not the exact-operation proof checks used by [equality-dependency detection](./equality_dependencies.md). Mathematical equivalence refers to exact arithmetic; accepted floating-point transformations can incur rounding residuals.

## Recovery

Original primal coordinates are unchanged by row combinations. After reversing any later reductions, postsolve returns those coordinates and omits auxiliary variables from the original solution.

For target multipliers \\(\widetilde y_i\\) and reference multiplier \\(\widetilde y_r\\) in the transformed problem, recovery applies

\\[
y_r=\widetilde y_r-\sum_i\alpha_i\widetilde y_i,
\qquad y_i=\widetilde y_i.
\\]

This reverses the row combinations in stationarity under the [shared signed multiplier convention](../problem_formulation.md#recovery-and-optimality). With an activity variable, \\(\widetilde y_r\\) belongs to the new defining equality; its stationarity makes the recovered original row multiplier equal to the activity bound multiplier in exact arithmetic, giving the required original-side sign.

Forward warm-start mapping evaluates each activity variable from its saved original row expression. It assigns the original reference multiplier to that activity variable's bound multiplier and adds the target contributions to the defining equality's multiplier. Earlier and later transformations compose through the recovery tape.

## Configuration and scheduling

`rules.sparsification` defaults to `true` and remains enabled in the aggressive preset. `sparsification.allow_auxiliary_variables` defaults to `true`; setting it to `false` restricts reference rows to equalities. The aggressive preset uses this equality-only mode.

`sparsification.work_limit` defaults to \\(\max(8(\mathrm{nnz}(A)+B),1024)\\), where \\(B\\) counts the packed bound entries of live variables: one for a fixed variable, otherwise one per finite side. Work is charged for candidate scans and estimated row updates. The reference-length and numerical screens are internal constants rather than configurable fields.

The pass runs once after equality-dependency detection and before redundant-bound removal, when enabled and earlier stages have not exhausted the soft time budget. Successful groups trigger local cleanup, bound propagation, and equality substitutions. Work limits and periodic deadline checks can leave further cancellations unexplored; the budget is not a hard interruption of every row-group operation.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
