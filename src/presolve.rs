//! Presolve entry point, working-model preparation, and result packing.
use crate::{
    executor::Executor,
    matrix::linked::LinkedMatrix,
    model::{
        Model, RowDomain,
        tape::{Certificate, Recovery},
    },
    postsolve::{Coordinates, OriginalMap, Postsolve, PrimalCertificate, SolutionRef},
    problem::{Bounds, Cone, Constraint, Problem, row_indices},
    result::{Outcome, PresolveResult, ReducedProblem, Size, Stats, UnboundednessCertificate},
    rules::Stats as RunStats,
    settings::Settings,
};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// Longest budget the scheduler tracks. Larger settings mean no limit and
/// would overflow `Instant` arithmetic.
const MAX_BUDGET: Duration = Duration::from_secs(1 << 32);

/// Failure to create the requested execution resources.
#[derive(Debug, thiserror::Error)]
#[error("failed to initialize presolver threads: {0}")]
pub struct InitError(#[from] rayon::ThreadPoolBuildError);

/// Reusable presolve configuration and its dedicated execution resources.
/// Each call owns a separate working model and recovery tape. Results do not
/// borrow this object, and concurrent calls may share it through `&self`.
#[derive(Debug)]
pub struct Presolver {
    settings: Settings,
    executor: Executor,
}

/// Default settings run serially, so construction cannot fail.
impl Default for Presolver {
    fn default() -> Self {
        Self {
            settings: Settings::default(),
            executor: Executor::Serial,
        }
    }
}

impl Presolver {
    /// Configure execution once. A thread count of 1 creates no worker threads;
    /// 0 lets Rayon choose automatically. Pool creation errors are returned.
    pub fn new(settings: Settings) -> Result<Self, InitError> {
        let executor = Executor::new(settings.threads)?;
        Ok(Self { settings, executor })
    }

    /// Immutable settings used for every call.
    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Effective execution thread count, including automatic selection.
    pub fn threads(&self) -> usize {
        self.executor.threads()
    }

    /// Consume a problem, reusing this presolver's threads. The time budget and
    /// elapsed statistic start fresh for each call and exclude `Self::new`.
    /// No constraint output matrices are built until explicitly exported.
    /// Input validity is the caller's responsibility.
    pub fn presolve(&self, problem: Problem) -> PresolveResult {
        presolve_owned(problem, &self.settings, &self.executor, Instant::now())
    }
}

fn presolve_owned(
    mut problem: Problem,
    settings: &Settings,
    executor: &Executor,
    start: Instant,
) -> PresolveResult {
    // Preserve the input layout for certificates and postsolve.
    let original_columns = problem.variable_count();
    let implicit_bounds = problem.variable_bounds.is_empty();
    let (linear_rows, conic_rows) = row_indices(&problem.rows);

    let budget = settings.time_limit.min(MAX_BUDGET);
    let mut model = working_model(&mut problem, settings, start, budget);
    let before = initial_size(&model, conic_rows.is_empty());

    let remaining = budget.saturating_sub(start.elapsed());
    let (run_stats, certified) = match model.run(remaining, executor) {
        Ok(run_stats) => (run_stats, None),
        Err(certificate) => {
            let original = OriginalMap {
                columns: original_columns,
                linear: &linear_rows,
                conic: &conic_rows,
            };
            let outcome = certificate_outcome(certificate, &model, original);
            // A certificate ends the run without returning scheduler statistics.
            (RunStats::default(), outcome)
        }
    };

    let mut stats = collect_stats(&mut model, before, run_stats);
    let outcome = match certified {
        Some(outcome) => outcome,
        None => finish(
            model,
            problem,
            (linear_rows, conic_rows),
            implicit_bounds,
            &mut stats,
        ),
    };

    stats.elapsed = start.elapsed();
    stats.time_limit_reached |= stats.elapsed >= settings.time_limit;
    PresolveResult { outcome, stats }
}

/// Build the working model, taking the input's editable storage and objective.
fn working_model(
    problem: &mut Problem,
    settings: &Settings,
    start: Instant,
    budget: Duration,
) -> Model {
    let rows = problem
        .rows
        .iter()
        .map(|&row| match row {
            Constraint::Linear(b) => RowDomain::Linear(b),
            Constraint::Cone { rhs, block } => RowDomain::Cone { rhs, block },
        })
        .collect();
    let bounds = if problem.variable_bounds.is_empty() {
        vec![Bounds::FREE; problem.variable_count()]
    } else {
        std::mem::take(&mut problem.variable_bounds)
    };
    let a = &problem.a;
    let a = LinkedMatrix::from_columns(a.rows(), a.columns(), |j| a.as_ref().column(j));
    let mut model = Model::from_parts(a, problem.take_objective(), rows, bounds);
    model.objective.constant = problem.c0;
    model.configure(settings, start.checked_add(budget));
    model.set_cones(problem.cones.clone());
    model
}

/// Express a recovered certificate in the caller's coordinates. An improving
/// ray alone cannot prove unboundedness, so fall back to finishing the model
/// if we cannot verify a feasible point.
fn certificate_outcome(
    certificate: Certificate,
    model: &Model,
    original: OriginalMap<'_>,
) -> Option<Outcome> {
    match certificate.mode {
        Recovery::PrimalInfeasibility => {
            let (y, z, conic_dual) = original.gather_dual(&certificate.point);
            Some(Outcome::Infeasible(PrimalCertificate { y, z, conic_dual }))
        }
        Recovery::DualInfeasibility => {
            let mut point = feasible_point(model)?;
            point.truncate(original.columns);
            let ray = original.gather(certificate.point, Vec::new()).x;
            Some(Outcome::Unbounded(UnboundednessCertificate { point, ray }))
        }
        Recovery::Solution => unreachable!(),
    }
}

/// Collect model counters even when a certificate stopped the scheduler.
fn collect_stats(model: &mut Model, before: Size, run: RunStats) -> Stats {
    Stats {
        equalities: model.equality_stats,
        elapsed: Duration::ZERO,
        time_limit_reached: run.time_limit,
        before,
        after: None, // Set by finish unless a certificate ends presolve.
        parallel_comparisons: run.parallel_comparisons,
        quadratic_changed: model.objective.p.revision != 0,
        reductions: std::mem::take(&mut model.reductions),
        phases: model.phases,
    }
}

/// Hand the input back untouched, or pack the reduced model.
fn finish(
    model: Model,
    problem: Problem,
    input_rows: (Vec<usize>, Vec<usize>),
    implicit_bounds: bool,
    stats: &mut Stats,
) -> Outcome {
    if model.revision == 0 {
        stats.after = Some(stats.before);
        unchanged(model, problem, implicit_bounds)
    } else {
        stats.after = Some(size(&model));
        pack(model, problem, input_rows, stats.before)
    }
}

/// Return the input allocations; empty input bounds stay empty.
fn unchanged(model: Model, mut problem: Problem, implicit_bounds: bool) -> Outcome {
    problem.c = model.objective.c;
    if !implicit_bounds {
        problem.variable_bounds = model.bounds;
    }
    Outcome::Unchanged(problem)
}

/// Verify a cheap candidate only when a recession ray has been discovered.
/// Failure to find a witness simply returns a reduced or unchanged problem.
fn feasible_point(model: &Model) -> Option<Vec<f64>> {
    let mut p = model.point();
    for (j, b) in model.bounds.iter().enumerate() {
        if model.alive[j] {
            p.x[j] = 0.0_f64.max(b.lower).min(b.upper);
        }
    }
    for (i, row) in model.rows.iter().enumerate() {
        if let RowDomain::Linear(b) = row {
            let value = model.a.row(i).iter().map(|(j, a)| a * p.x[j]).sum::<f64>();
            if !b.contains(value) {
                return None;
            }
        }
    }
    for (block, rows) in model.cone_rows.iter().enumerate() {
        let rhs: Vec<_> = rows
            .iter()
            .filter_map(|&i| match model.rows[i] {
                RowDomain::Cone { rhs, block: b } if b == block => {
                    Some(rhs - model.a.row(i).iter().map(|(j, a)| a * p.x[j]).sum::<f64>())
                }
                _ => None,
            })
            .collect();
        if !rhs.is_empty()
            && !matches!(
                model.cones[block].classify(&rhs, 0.),
                crate::problem::Membership::Inside
            )
        {
            return None;
        }
    }
    model.postsolve.recover(&mut p, Recovery::Solution);
    // Auxiliary columns are appended; the caller truncates to input dimensions.
    Some(p.x)
}

/// Before reductions, every column is alive. Only conic inputs require a
/// row scan to count linear and conic nonzeros separately.
fn initial_size(model: &Model, all_rows_linear: bool) -> Size {
    if !all_rows_linear {
        return size(model);
    }
    Size {
        variables: model.objective.c.len(),
        linear_rows: model.rows.len(),
        conic_rows: 0,
        a_nonzeros: model.a.nnz(),
        g_nonzeros: 0,
        p_nonzeros: model.objective.p.nnz(),
    }
}

fn size(model: &Model) -> Size {
    let mut size = Size {
        variables: model.alive.iter().filter(|&&v| v).count(),
        p_nonzeros: model.objective.p.nnz(),
        ..Size::default()
    };
    for (i, row) in model.rows.iter().enumerate() {
        match row {
            RowDomain::Linear(_) => {
                size.linear_rows += 1;
                size.a_nonzeros += model.a.row(i).len();
            }
            RowDomain::Cone { .. } => {
                size.conic_rows += 1;
                size.g_nonzeros += model.a.row(i).len();
            }
            RowDomain::Deleted => (),
        }
    }
    size
}
/// Surviving columns and rows of the working model, in stable indices, with
/// the cone blocks that keep at least one coordinate.
struct Survivors {
    columns: Vec<usize>,
    linear_rows: Vec<usize>,
    conic_rows: Vec<usize>,
    cones: Vec<Cone>,
}

fn survivors(model: &Model) -> Survivors {
    let columns = (0..model.alive.len()).filter(|&j| model.alive[j]).collect();
    let linear_rows = (0..model.rows.len())
        .filter(|&i| matches!(model.rows[i], RowDomain::Linear(_)))
        .collect();
    let mut conic_rows = Vec::new();
    let mut cones = Vec::new();
    for (block, block_rows) in model.cone_rows.iter().enumerate() {
        let surviving: Vec<_> = block_rows
            .iter()
            .copied()
            .filter(|&i| matches!(model.rows[i], RowDomain::Cone { block: b, .. } if b == block))
            .collect();
        if !surviving.is_empty() {
            cones.push(model.cones[block]);
            conic_rows.extend(surviving);
        }
    }
    Survivors {
        columns,
        linear_rows,
        conic_rows,
        cones,
    }
}

/// Inverse of a compact-to-stable map; unmapped stable indices hold `usize::MAX`.
fn inverse(map: &[usize], len: usize) -> Vec<usize> {
    let mut out = vec![usize::MAX; len];
    for (at, &j) in map.iter().enumerate() {
        out[j] = at;
    }
    out
}

/// The recovery map takes the survivor index vectors and the model's tape.
fn build_postsolve(
    model: &mut Model,
    (input_linear, input_conic): (Vec<usize>, Vec<usize>),
    survivors: Survivors,
    before: Size,
) -> (Postsolve, Vec<Cone>) {
    let coordinates = Coordinates {
        compact_to_stable_columns: Arc::new(survivors.columns),
        compact_to_stable_linear_rows: survivors.linear_rows,
        compact_to_stable_conic_rows: survivors.conic_rows,
    };
    // Surviving cone coordinates keep their input position for slack copies.
    let original_positions = if input_conic.is_empty() {
        Vec::new()
    } else {
        inverse(&input_conic, model.rows.len())
    };
    let transformed: std::collections::HashSet<_> =
        if coordinates.compact_to_stable_conic_rows.is_empty() {
            std::collections::HashSet::new()
        } else {
            model
                .postsolve
                .records
                .iter()
                .filter_map(|record| {
                    if let crate::model::tape::Record::SocAggregated { row, .. } = record {
                        Some(*row)
                    } else {
                        None
                    }
                })
                .collect()
        };
    let direct_slacks = coordinates
        .compact_to_stable_conic_rows
        .iter()
        .enumerate()
        .filter(|&(_, i)| !transformed.contains(i))
        .map(|(at, &i)| (original_positions[i], at))
        .collect();
    let postsolve = Postsolve {
        total_columns: model.bounds.len(),
        total_rows: model.rows.len(),
        original_columns: before.variables,
        tape: std::mem::take(&mut model.postsolve),
        direct_slacks,
        coordinates,
        input_linear,
        input_conic,
    };
    (postsolve, survivors.cones)
}

/// Pack the working model's survivors into a new problem. The input Hessian
/// is reused when presolve neither edited it nor removed a column.
fn compact_problem(
    model: Model,
    original: Problem,
    coordinates: &Coordinates,
    cones: Vec<Cone>,
    before: Size,
) -> Problem {
    let compact_to_stable_columns = &coordinates.compact_to_stable_columns;
    let stable_to_compact_columns = inverse(compact_to_stable_columns, model.alive.len());
    let n = compact_to_stable_columns.len();
    let p = if model.objective.p.revision == 0
        && compact_to_stable_columns
            .iter()
            .copied()
            .eq(0..before.variables)
    {
        original.p
    } else if original.p.is_some() || model.objective.p.nnz() != 0 {
        Some(
            model
                .objective
                .p
                .pack_upper(compact_to_stable_columns, &stable_to_compact_columns),
        )
    } else {
        None
    };
    let mut c = model.objective.c;
    let mut bounds = model.bounds;
    for (j, &old) in compact_to_stable_columns.iter().enumerate() {
        c[j] = c[old];
        bounds[j] = bounds[old];
    }
    c.truncate(n);
    bounds.truncate(n);
    let packed_rows: Vec<usize> = coordinates
        .compact_to_stable_linear_rows
        .iter()
        .chain(&coordinates.compact_to_stable_conic_rows)
        .copied()
        .collect();
    let mut domains = Vec::new();
    for &i in &coordinates.compact_to_stable_linear_rows {
        let RowDomain::Linear(b) = model.rows[i] else {
            unreachable!()
        };
        domains.push(Constraint::Linear(b));
    }
    let mut block_index = 0;
    let mut last_block = None;
    for &i in &coordinates.compact_to_stable_conic_rows {
        let RowDomain::Cone { rhs, block } = model.rows[i] else {
            unreachable!()
        };
        if last_block.is_some_and(|b| b != block) {
            block_index += 1;
        }
        last_block = Some(block);
        domains.push(Constraint::Cone {
            rhs,
            block: block_index,
        });
    }
    Problem {
        p,
        c,
        c0: model.objective.constant,
        variable_bounds: bounds,
        rows: domains,
        cones,
        a: model.a.pack(&packed_rows, &stable_to_compact_columns, n),
    }
}

fn pack(
    mut model: Model,
    original: Problem,
    input_rows: (Vec<usize>, Vec<usize>),
    before: Size,
) -> Outcome {
    let survivors = survivors(&model);
    let (postsolve, cones) = build_postsolve(&mut model, input_rows, survivors, before);
    let coordinates = &postsolve.coordinates;
    if coordinates.compact_to_stable_columns.is_empty()
        && coordinates.compact_to_stable_linear_rows.is_empty()
        && coordinates.compact_to_stable_conic_rows.is_empty()
    {
        return Outcome::Solved(postsolve.recover_solution(SolutionRef {
            x: &[],
            y: &[],
            z: &[],
            conic_dual: &[],
            conic_slack: &[],
        }));
    }
    let problem = compact_problem(model, original, &postsolve.coordinates, cones, before);
    Outcome::Reduced(Box::new(ReducedProblem { problem, postsolve }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::CscMatrix;
    #[test]
    fn auxiliary_replacing_an_original_column_rebuilds_the_hessian() {
        let p = CscMatrix::from_triplets(2, 2, vec![0, 1], vec![0, 1], vec![2., 3.]).unwrap();
        let mut original = Problem {
            p: Some(p),
            c: vec![0.; 2],
            c0: 0.,
            a: CscMatrix::from_parts(1, 2, vec![0, 1, 2], vec![0, 0], vec![1., 1.]),
            rows: vec![Constraint::Linear(Bounds {
                lower: f64::NEG_INFINITY,
                upper: 2.,
            })],
            variable_bounds: vec![],
            cones: vec![],
        };
        let mut model = Model::from_parts(
            LinkedMatrix::from_columns(1, 2, |j| original.a.as_ref().column(j)),
            original.take_objective(),
            vec![RowDomain::Linear(Bounds {
                lower: f64::NEG_INFINITY,
                upper: 2.,
            })],
            vec![Bounds::FREE; 2],
        );
        let before = size(&model);
        assert!(model.fix(0, 1.));
        model.add_variable(Bounds::FREE);
        let Outcome::Reduced(r) = pack(model, original, (vec![0], vec![]), before) else {
            panic!()
        };
        let p = r.problem.p.as_ref().unwrap().as_ref();
        assert_eq!(p.column(0).collect::<Vec<_>>(), [(0, 3.)]);
        assert_eq!(p.column(1).count(), 0);
        assert_eq!(r.problem.c0, 1.);
    }
}
