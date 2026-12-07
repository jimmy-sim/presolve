# Equality-dependency detection

Equality-dependency detection removes a linear equality when a verified combination of other equalities already implies it. It can also produce an infeasibility certificate when a verified combination cancels every variable but leaves a sufficiently large nonzero right-hand side.

Unlike [network-equality elimination](./network_equalities.md), this rule does not require a balanced two-occurrence incidence pattern. It uses bounded elimination in scratch storage, retaining a proof in terms of original model rows. Surviving constraints, variables, bounds, and objective data are not rewritten by the scratch elimination.

## Example

Suppose

\\[
x+y=3,\qquad x-y=1,\qquad 2x=4.
\\]

The third equation is the sum of the first two. Subtracting those two equations from it gives \\(0=0\\), so the third can be removed. The feasible values \\(x=2,y=1\\) and every objective defined on them remain unchanged.

If the third equation were instead \\(2x=5\\), the same subtraction would give \\(0=1\\), proving inconsistency in exact arithmetic. The implementation additionally applies a scaled feasibility margin before returning a certificate.

These examples describe the dependency argument; other enabled rules may simplify such short rows before this final pass is reached.

## Scratch elimination and proof

Use the [shared equality notation](../problem_formulation.md). To reduce candidate row \\(i\\), the code copies its coefficients and right-hand side into scratch storage and starts a proof with weight one on that original row.

A stored basis row has a pivot column \\(k\\), pivot value \\(v\\), scratch coefficients \\(q\\), right-hand side \\(d\\), and its own original-row proof. If the candidate scratch row \\(r\\) has a nonzero coefficient in column \\(k\\), compute

\\[
\alpha=r_k/v,
\qquad r^{\prime}=r-\alpha q,
\qquad \rho^{\prime}=\rho-\alpha d.
\\]

The proof weights undergo the same subtraction. Thus at each accepted step the scratch equation represents a verified linear combination of original equalities:

\\[
r=\sum_j\pi_jA_{j:},
\qquad \rho=\sum_j\pi_jb_j.
\\]

The chosen pivot must actually cancel exactly. An elimination step that fails arithmetic or scratch-size checks abandons this candidate without partially rewriting the model.

### Redundancy

If the scratch row and right-hand side both become exactly zero, the proof gives a dependency. With weight one on candidate \\(i\\), define \\(\lambda_j=-\pi_j\\) for its other proof rows. Then

\\[
A_{i:}=\sum_{j\ne i}\lambda_jA_{j:},
\qquad b_i=\sum_{j\ne i}\lambda_jb_j.
\\]

The candidate equality can be removed. In exact arithmetic, the original and reduced problems have the same feasible variable vectors and objective values, and hence the same optimal solutions.

If nonzero coefficients remain, the candidate may become another scratch basis row, using a largest-magnitude coefficient as pivot. Once the basis-size limit is reached, later candidates can still be checked against the existing basis, but no further basis rows are added.

### Contradiction

If all coefficients cancel but \\(\rho\ne0\\), the combination says \\(0=\rho\\). Let

\\[
\sigma=\sum_j|\pi_jb_j|.
\\]

The implementation returns a certificate only when

\\[
|\rho|>\varepsilon(1+\sigma),
\\]

where \\(\varepsilon\\) is `numerics.feasibility`. It scales the proof weights by the sign of \\(\rho\\), making their right-hand-side combination positive under the library's infeasibility-certificate convention.

A smaller contradiction is left in the model rather than deleted as redundant or rounded to zero. A search that stops or skips a candidate does not establish independence or feasibility.

## Candidate selection and numerical checks

Only nonempty linear equality rows within the configured input-length limit enter the search. Quadratic objective terms and cone constraints elsewhere do not prevent searching this linear subsystem.

When the allowance makes it worthwhile, preprocessing peels rows that contain a column appearing nowhere else in the eligible equality subsystem. Such a row cannot participate in a dependency within that subsystem. Peeling can expose more private columns and continue recursively. These rows are omitted only from the search, not removed from the optimization problem. Inequalities and excluded oversized equalities do not contribute to the subsystem degrees. Small budgets can bypass this preprocessing and go directly to elimination.

The code uses floating-point arithmetic with explicit checks on products, differences, proof updates, and pivot cancellation. Multiplications use a fused-multiply-add residual test together with a conservative threshold for tiny nonzero products; subtraction checks its rounding residual. Nonfinite, inexact, or insufficiently safe operations reject the candidate. A nearly dependent row is not treated as exactly dependent through a rank tolerance.

The input row-length limit also applies to intermediate scratch coefficient rows. Work accounting and deadline checks bound scanning, preprocessing, proof construction, and elimination. Consequently, this is a bounded dependency search, not a guarantee of a full-rank retained equality matrix.

## Recovery

No primal variable needs reconstruction for a deleted equality. Reverse postsolve sets its row multiplier to zero, leaving the reduced problem's other recovered multipliers in place.

Forward warm-start mapping uses the saved relation. For a deleted row \\(i\\), each proof row receives

\\[
y_j^{\prime}=y_j+\lambda_jy_i,
\qquad y_i^{\prime}=0.
\\]

The row relation preserves \\(A^Ty\\) and the equality contribution to the dual objective in exact arithmetic. Reversing this mapping need not reproduce the original, potentially nonunique multiplier vector. Certificates and solutions are also mapped through earlier reductions by ordinary postsolve.

## Configuration and scheduling

`rules.equality_dependencies` defaults to `false`; the aggressive preset enables it. The independent `dependencies` controls have these defaults:

| Field | Default | Meaning |
| --- | --- | --- |
| `max_row_length` | `128` | Maximum input and intermediate scratch coefficient-row length. |
| `max_basis_rows` | `64` | Maximum number of stored scratch basis rows. |
| `work_limit` | `WorkLimit::Default` | Allowance of four times the current constraint nonzero count. |

A zero work allowance, basis-size limit, or row-length limit disables the search. The aggressive preset enables the rule without changing these dependency-specific defaults; each control remains configurable.

The pass runs once after the main exploration loop and before sparsification, when enabled and the preceding stages have not exhausted the soft time budget. Successful deletions trigger local cleanup, bound propagation, and equality substitutions. Earlier accepted deletions remain valid if a later search step reaches a limit.

See [Settings](../settings.md) and [Rule Scheduling](../scheduling.md) for the surrounding controls and order.
