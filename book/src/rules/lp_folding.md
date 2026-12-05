# LP folding

LP folding compresses a linear program using verified groups of variables and constraint rows. It restricts variables in each group to a common value and keeps one constraint per row group. The grouping proof ensures that any original feasible point can be averaged into this form without changing its objective value in exact arithmetic.

Unlike [parallel-column aggregation](./parallel_columns.md), the representative variable stores a common value, not the sum of the original variables. Groups need not have identical individual rows or columns; their connections must match at the group level. The implementation requires a linear objective and no cone blocks.

## Example

Consider

\\[
\min\;x_1+x_2+x_3+x_4,
\qquad x_1+x_2=2,\quad x_3+x_4=2,
\qquad x_j\ge0.
\\]

All four variables have the same cost, bounds, and connection pattern to the group of two rows. The rows also have the same bounds and coefficient pattern to the variable group. Folding can represent all four variables by a common value \\(z\\), giving

\\[
\min\;4z,\qquad 2z=2,\qquad z\ge0.
\\]

The reduced solution \\(z=1\\) lifts to \\(x_1=x_2=x_3=x_4=1\\), with objective value \\(4\\).

The original constraints did not require the variables to be equal. For example, \\((0,2,\tfrac12,\tfrac32)\\) is also feasible and has the same cost. Averaging those four coordinates gives \\(1\\), a feasible common representative. Postsolve need not restore a particular asymmetric original point.

## Finding groups

The implementation starts with candidate classes:

- Linear rows are grouped by identical lower bounds, upper bounds, and nonzero counts.
- Live variables are grouped by identical linear costs, lower bounds, upper bounds, and column lengths.

These initial similarities do not yet justify compression. The pass alternates row and column refinement. Each row records the multiset of its nonzero coefficients paired with the current variable-class labels. Columns use the analogous multiset of coefficients and row-class labels. Different signatures split a class; refinement never merges previously separated classes.

Coefficient values are compared by their exact floating-point representations, treating positive and negative zero alike. Equality of multisets is a conservative sufficient condition for the required group identities, rather than a search for every mathematically possible compression.

The pass accepts only a stable partition. If the round, work, or time limit prevents completing refinement, it skips compression. If every class becomes a singleton, no compression is possible through that partition.

## Mathematical formulation

Use the [shared linear problem notation](../problem_formulation.md), with \\(P=0\\). Let \\(B_p\\) be a row class and \\(C_q\\) a variable class. Rows within \\(B_p\\) have common bounds \\(\ell_p,u_p\\); variables within \\(C_q\\) have common bounds \\(L_q,U_q\\) and cost \\(c_q\\).

A verified equitable partition has both block-sum properties:

- For every row in \\(B_p\\), the sum of coefficients into \\(C_q\\) is the same.
- For every column in \\(C_q\\), the sum of coefficients from \\(B_p\\) is the same.

The exact multiset checks establish these identities without a proportionality tolerance. Define the reduced coefficient using any row \\(i\in B_p\\):

\\[
\overline A_{pq}=\sum_{j\in C_q}A_{ij}.
\\]

For one common variable \\(z_q\\) per class, the reduced problem is

\\[
\min_z\;\sum_q |C_q|c_qz_q+c_0,
\qquad \ell_p\le\sum_q\overline A_{pq}z_q\le u_p,
\qquad L_q\le z_q\le U_q.
\\]

The representative keeps the original class bounds. Its cost is multiplied by the number of variables it represents; the objective constant is unchanged. One representative row keeps the common row bounds, and its coefficients are summed over each variable class.

### Feasibility and optimality

Given an original feasible point, project it by averaging within each variable class:

\\[
z_q=\frac{1}{|C_q|}\sum_{j\in C_q}x_j.
\\]

Averages satisfy the common variable bounds. The two block-sum identities make the reduced activity equal to the average original activity within its row class:

\\[
\sum_q\overline A_{pq}z_q
=\frac{1}{|B_p|}\sum_{i\in B_p}(Ax)_i.
\\]

Thus the common row bounds remain satisfied. Identical costs within each variable class also preserve the objective.

Conversely, lift a reduced feasible point by setting every \\(x_j=z_q\\) for \\(j\in C_q\\). The row-sum identity ensures that all original rows satisfy their bounds, and the objective equals the reduced objective.

In exact arithmetic, folding preserves feasibility, the optimal value, and the ability to recover an original optimum when one exists. The correspondence is not one-to-one: projection followed by lifting averages an asymmetric original point instead of reproducing it. The same linear mappings also project and lift feasible recession directions.

## Numerical safeguards and construction

The partition proof uses exact coefficient multisets; tolerance-only matches are not accepted. Constructing the compressed problem still requires floating-point arithmetic. Coefficient sums use an error-free expansion before rounding the result, and scaled objective coefficients use ordinary multiplication. These operations can round even when the partition identities are exact.

Nonfinite scaled costs, nonfinite intermediate coefficient sums, or nonfinite exported sums reject compression. Reduced rows and objective coefficients are prepared before the matrix is changed. Singleton classes that require no coefficient changes can retain their existing rows without reconstruction.

## Recovery

Postsolve copies the representative primal value to every original variable in its class. It distributes the representative's signed variable-bound multiplier equally among those variables. The retained row multiplier is similarly divided equally among all original rows in that row class, using the [shared multiplier signs](../problem_formulation.md#recovery-and-optimality).

Row-class and variable-class sizes can differ; each multiplier uses its own class size. For example, in the example above a reduced row multiplier is split between two rows, while a reduced bound multiplier is split between four variables. Earlier reductions are then reversed in the usual postsolve order.

Forward warm-start mapping averages primal values within variable classes and sums their bound multipliers. It sums row multipliers within row classes. Lifting a mapped warm start need not reproduce its original asymmetric values or multipliers.

## Configuration and scheduling

`rules.lp_folding` defaults to `true` and remains enabled in the aggressive preset. A nonzero Hessian or any cone block excludes folding. An explicitly supplied Hessian containing no nonzeros does not exclude it.

When enabled and time remains, folding runs once before ordinary substitutions, preserving opportunities that asymmetric pivot choices could destroy. For eligible linear models, enabled singleton-row elimination first transfers row-encoded bounds onto variables. Subsequent rules can simplify the folded problem further.

`folding.max_rounds` defaults to 16 alternating refinement rounds; zero disables the pass. `folding.work_limit` defaults to \\(64\,\mathrm{nnz}(A)+m+n\\), where \\(m,n\\) are the current row and variable storage lengths. The allowance accounts for scans, signature construction, and compressed-row construction; deadline checks can stop the pass. A budget-limited search does not prove that useful folding is absent.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
