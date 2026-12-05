# Quadratic elimination

Quadratic elimination removes a free variable that appears in no constraints but is coupled to other variables through the quadratic objective. It minimizes over that variable analytically, substitutes its minimizing expression into the objective, and saves the expression for postsolve.

Unlike [fixed-variable elimination](./fixed_variables.md), the replacement is generally an affine function of the surviving variables rather than a constant. Independent empty columns are handled by the scalar minimization described in [empty-column elimination](./empty_columns.md).

## Example

Consider

\\[
\min_{x,y}\;\tfrac12(x^2+2xy+3y^2)+x,
\qquad y\ge1,
\\]

where \\(x\\) has no bounds and appears in no constraint. For any fixed \\(y\\), the objective is strictly convex in \\(x\\). Its derivative vanishes at

\\[
x+y+1=0,\qquad x=-(1+y).
\\]

Substitution gives the reduced problem

\\[
\min_y\;y^2-y-\tfrac12,
\qquad y\ge1.
\\]

The reduced optimum is \\(y=1\\), and postsolve restores \\(x=-2\\). Both objective values are \\(-\tfrac12\\).

If \\(x\\) instead has bounds \\(-1\le x\le1\\), its best value for a given \\(y\\) is the expression \\(-(1+y)\\) clipped to that interval. In this example, \\(y\ge1\\) makes the unconstrained minimizer at most \\(-2\\), so clipping always gives \\(x=-1\\). In general, clipping can produce a piecewise expression rather than a single affine one. The implementation conservatively retains all bounded coupled variables, including special cases like this one where a constant replacement could be proved.

## Mathematical formulation

Use the [shared quadratic objective and notation](../problem_formulation.md). Let \\(R\\) contain every variable index except \\(k\\), and suppose \\(x_k\\) is free and absent from all linear and cone rows. Write

\\[
p=P_{kk}>0,\qquad v=P_{Rk}.
\\]

The part of the objective depending on \\(x_k\\) is

\\[
\tfrac12p x_k^2+(c_k+v^Tx_R)x_k.
\\]

Its unique minimizer for each fixed \\(x_R\\) is

\\[
x_k^{\star}(x_R)=-\frac{c_k+v^Tx_R}{p}
=\delta+s^Tx_R,
\qquad \delta=-c_k/p,\quad s=-v/p.
\\]

### Reduced objective

Substituting the minimizer yields

\\[
P_{\mathrm{red}}=P_{RR}-\frac{vv^T}{p},
\qquad c_{\mathrm{red}}=c_R-\frac{c_k}{p}v,
\qquad c_{0,\mathrm{red}}=c_0-\frac{c_k^2}{2p}.
\\]

The Hessian update is the Schur complement of the positive diagonal pivot. For a positive semidefinite original Hessian, the reduced Hessian is also positive semidefinite in exact arithmetic.

No constraint contains the eliminated variable, so all remaining constraint coefficients, row bounds, cone blocks, and variable bounds remain unchanged, apart from removing the empty column and packing the surviving coordinates.

### Optimality guarantee

Completing the square gives

\\[
f(x_k,x_R)=f_{\mathrm{red}}(x_R)
+\tfrac12p\bigl(x_k-x_k^{\star}(x_R)\bigr)^2.
\\]

Thus every original feasible point projects to a reduced feasible point with no larger objective. Every reduced feasible point can be extended by the minimizing expression to an original feasible point with exactly the same objective value.

In exact arithmetic, the reduction preserves feasibility and the optimal value, and permits recovery of an original optimum when one exists. It does not preserve every original feasible point or its objective value: different choices of the eliminated coordinate can have larger cost.

## Applicability and numerical safeguards

The rule considers live variables with no constraint entries, no finite bounds, and quadratic cross terms. The pivot diagonal must be finite and strictly positive. The empty-column search limits candidates to Hessian rows with at most 16 stored nonzero entries, including the diagonal. This limit is an internal constant.

The offset, slopes, and transformed objective data must be finite. The shared objective-substitution routine prepares its updates and checks fill and Hessian growth before changing the objective. An unsuccessful elimination leaves the mathematical problem unchanged and does not establish infeasibility. A rejected candidate is not retried against the same Hessian revision.

`substitution_fill` limits newly introduced Hessian coefficients. Net growth in total Hessian nonzeros is always forbidden for this rule, even when `allow_hessian_growth` is enabled for other substitutions. A long sequence of eliminations that densifies the objective is left to the solver's factorization machinery.

## Recovery

Postsolve evaluates the saved expression \\(x_k=\delta+s^Tx_R\\) after recovering the surviving variables on which it depends. Successive eliminations are reversed in reverse order.

The eliminated variable's signed bound multiplier is set to zero: it was free, its constraint column was empty, and the minimizing expression satisfies its stationarity equation

\\[
P_{kk}x_k+P_{kR}x_R+c_k=0.
\\]

For a recovered primal recession direction, the offset is omitted, giving \\(d_k=s^Td_R\\). Earlier reductions retain their ordinary postsolve recovery.

## Configuration and scheduling

Both `rules.empty_columns` and `rules.quadratic_elimination` must be enabled for this elimination path to run. Both default to `true` and remain enabled in the aggressive preset. Disabling quadratic elimination still permits independent empty-column minimization when empty-column cleanup is enabled.

The rule runs within empty-column cleanup rather than as a separate global search. It shares the `substitution_fill` limit, whose default is 64, and applicable deadline checks in the objective update. It has no separate configurable work allowance. Increasing the fill cap or selecting the aggressive preset does not remove the 16-entry candidate limit or the no-Hessian-growth restriction.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
