// SPDX-License-Identifier: Apache-2.0
// Modified for this library; copyright and attribution notices are in NOTICE.
//! Rule families, organized by the model property they act on, and their
//! phase scheduling. Each family checks applicability and uses `Model`
//! mutations to update sparse storage, work queues, and recovery records
//! together. Cheap cleanup surrounds fast and medium exploration; a cycle
//! ends after medium exploration.

mod bound_shift;
mod bounds;
mod cones;
mod convex_dominance;
mod dependencies;
pub(crate) mod dominated_columns;
mod dual_fixing;
pub(crate) mod dual_propagation;
mod folding;
mod implied_free;
mod network;
mod parallel;
mod rows;
mod sparsification;
mod substitution;
mod variables;

use crate::{
    executor::Executor,
    model::{Model, tape::Certificate},
    settings::Progress,
};
use std::time::{Duration, Instant};

#[derive(Debug, Default)]
pub(crate) struct Stats {
    pub parallel_comparisons: usize,
    pub time_limit: bool,
}

impl Model {
    /// Repeat cheap cleanup until no model edits remain. Stable queue
    /// IDs allow later rules to create new singletons during this loop.
    fn cleanup(&mut self) -> Result<(), Certificate> {
        loop {
            let before = self.revision;
            if self.settings.rules.fixed_variables {
                self.fixed_variables();
            }
            if self.settings.rules.cones && !self.cones.is_empty() {
                self.simplify_cones()?;
            }
            if self.settings.rules.empty_columns {
                self.empty_columns()?;
            }
            if self.settings.rules.dual_fixing {
                self.simple_dual_fix()?;
            }
            if self.settings.rules.singleton_rows {
                self.singleton_rows()?;
            }
            if self.settings.rules.empty_rows {
                self.empty_rows()?;
            }
            if self.settings.rules.cones && !self.cones.is_empty() {
                self.simplify_cones()?;
            }
            if self.revision == before {
                break;
            }
        }
        Ok(())
    }

    /// Run every phase within `time`, the remaining part of the budget.
    pub fn run(&mut self, time: Duration, executor: &Executor) -> Result<Stats, Certificate> {
        let result = self.run_phases(time, executor);
        result.map_err(|mut certificate| {
            // The tape uses stable model indices, including when a
            // certificate ends exploration before final matrix packing.
            self.postsolve
                .recover(&mut certificate.point, certificate.mode);
            certificate
        })
    }

    fn run_phases(&mut self, time: Duration, executor: &Executor) -> Result<Stats, Certificate> {
        let start = Instant::now();
        // The entry point caps the budget, so this addition cannot overflow.
        let deadline = start + time;
        let mut stats = Stats::default();
        // Folding needs the original symmetry before asymmetric pivot choices.
        if self.settings.rules.lp_folding && start.elapsed() < time {
            // Conic callers encode variable bounds as singleton rows. Recover
            // those bounds before looking for symmetry, without choosing pivots.
            if self.settings.rules.singleton_rows
                && self.cones.is_empty()
                && self.objective.p.nnz() == 0
            {
                self.singleton_rows()?;
            }
            self.fold_lp(deadline);
        }
        let mut fast = true;
        let mut cycle_size = self.work_size();
        let mut cycle_revision = self.revision;
        loop {
            if start.elapsed() >= time {
                stats.time_limit = true;
                break;
            }
            self.cleanup()?;
            let before = self.work_size();
            let before_revision = self.revision;
            if fast {
                self.run_fast_phase(deadline)?;
                // Repeat fast phases under the selected progress policy,
                // then try the more expensive medium rules.
                fast = significant_progress(
                    self.settings.progress,
                    before,
                    self.work_size(),
                    before_revision != self.revision,
                );
            } else {
                self.run_medium_phase(deadline, executor, &mut stats)?;
                let after = self.work_size();
                if !significant_progress(
                    self.settings.progress,
                    cycle_size,
                    after,
                    cycle_revision != self.revision,
                ) {
                    break;
                }
                cycle_size = after;
                cycle_revision = self.revision;
                if matches!(self.settings.progress, Progress::AnyChange) {
                    // A pivot's degree or curvature can change without editing
                    // this equality itself. Revisit those candidates next cycle.
                    for (i, row) in self.rows.iter().enumerate() {
                        if matches!(row, crate::model::RowDomain::Linear(b) if b.equality()) {
                            match self.a.row(i).len() {
                                2 => self.queues.doubleton_rows.push(i),
                                3.. => self.queues.short_equalities.push(i),
                                _ => {}
                            }
                        }
                    }
                }
                fast = true;
            }
        }
        self.run_final_passes(deadline, executor, &mut stats)?;
        Ok(stats)
    }

    /// Apply cheap substitutions, with cleanup between the rule groups.
    fn run_fast_phase(&mut self, deadline: Instant) -> Result<(), Certificate> {
        self.phases.fast += 1;
        if self.settings.rules.singleton_columns {
            self.singleton_columns();
        }
        self.cleanup()?;
        if self.settings.rules.implied_free_equalities {
            self.implied_free_equalities(deadline);
        }
        if self.settings.rules.doubleton_equalities {
            self.doubleton_equalities();
        }
        if self.settings.rules.short_equalities {
            self.short_equalities(deadline);
        }
        self.cleanup()?;
        Ok(())
    }

    /// Search broader row and column relations before checking cycle progress.
    fn run_medium_phase(
        &mut self,
        deadline: Instant,
        executor: &Executor,
        stats: &mut Stats,
    ) -> Result<(), Certificate> {
        self.phases.medium += 1;
        if self.settings.rules.bound_propagation {
            self.propagate_rounds(deadline)?;
        }
        if self.settings.rules.dual_fixing {
            self.coupled_dual_fix();
        }
        self.cleanup()?;
        if self.settings.rules.implied_free_equalities {
            self.implied_free_equalities(deadline);
        }
        if self.settings.rules.short_equalities {
            self.short_equalities(deadline);
        }
        self.cleanup()?;
        if self.settings.rules.parallel_rows {
            stats.parallel_comparisons += self.parallel_rows(executor)?;
        }
        if self.settings.rules.parallel_columns {
            stats.parallel_comparisons += self.parallel_columns(executor)?;
        }
        if self.settings.rules.dominated_columns && self.settings.dominated_columns.general_search {
            self.dominated_columns()?;
        }
        self.cleanup()?;
        Ok(())
    }

    /// Run the final families in order, processing their local consequences.
    fn run_final_passes(
        &mut self,
        deadline: Instant,
        executor: &Executor,
        stats: &mut Stats,
    ) -> Result<(), Certificate> {
        if !stats.time_limit && self.settings.rules.equality_dependencies {
            if self.equality_dependencies(deadline)? > 0 {
                self.sparsify_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        if !stats.time_limit && self.settings.rules.sparsification {
            if self.sparsify_rows(deadline) > 0 {
                self.sparsify_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        if !stats.time_limit && self.settings.rules.redundant_bounds {
            self.remove_redundant_bounds();
        }
        // Removing implied bounds exposes free pivots and one-sided columns.
        // Visit them before dual propagation, while the independent switches
        // continue to control every consequence rule.
        if !stats.time_limit && self.settings.rules.implied_free_equalities {
            if self.implied_free_equalities(deadline) > 0 {
                self.substitution_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        if !stats.time_limit && self.settings.rules.bound_shift {
            if self.bound_shift(deadline) > 0 {
                self.substitution_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        // Dual propagation runs once, on the final model: implied-free columns
        // are exposed only now, and one pass here finds what repeated passes
        // in the medium phases would, without their per-phase sweeps.
        if !stats.time_limit && self.settings.rules.dual_propagation {
            if self.dual_propagation()? > 0 {
                // Drain the direct consequences only: new equalities feed the
                // substitution rules and fixed columns feed cleanup. A further
                // propagation round or bound sweep would cost more than the
                // few extra reductions it finds here.
                self.substitution_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        // Redundant-bound removal and substitution can expose homogeneous
        // incidence components. Search once on the final matrix, then drain
        // the consequences of the rows actually removed.
        if !stats.time_limit && self.settings.rules.network_equalities {
            if self.network_equalities(deadline) > 0 {
                self.substitution_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        if !stats.time_limit && self.settings.rules.convex_dominance {
            if self.convex_dominance(deadline) > 0 {
                self.cleanup()?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        // Revisit row coincidences exposed by final reductions, after the
        // redundant-bound choices have been made. Do not rerun that bound sweep.
        // parallel_rows itself skips an unchanged row/matrix revision.
        if !stats.time_limit
            && self.settings.final_parallel_scan
            && self.settings.rules.parallel_rows
        {
            let before = self.revision;
            stats.parallel_comparisons += self.parallel_rows(executor)?;
            if self.revision != before {
                self.substitution_cleanup(deadline)?;
            }
            stats.time_limit = Instant::now() >= deadline;
        }
        Ok(())
    }

    /// Bounds can expose rules without immediately shrinking the matrix.
    /// Extra rounds share a configurable work allowance and do not repeat
    /// global parallel scans.
    fn propagate_rounds(&mut self, deadline: Instant) -> Result<(), Certificate> {
        let mut tightened = self.propagate_bounds()?;
        let mut work = self
            .settings
            .propagation
            .work_limit
            .resolve((self.a.nnz() / 4).max(256));
        for _ in 0..self.settings.propagation.additional_rounds {
            if tightened == 0 || Instant::now() >= deadline {
                break;
            }
            let cost = self
                .queues
                .changed_activities
                .iter()
                .try_fold(0usize, |cost, i| {
                    let cost = cost.saturating_add(self.a.row(i).len());
                    (cost <= work).then_some(cost)
                });
            let Some(cost) = cost else { break };
            if cost == 0 {
                break;
            }
            work -= cost;
            self.cleanup()?;
            if self.settings.rules.singleton_columns {
                self.singleton_columns();
            }
            if self.settings.rules.implied_free_equalities {
                self.implied_free_equalities(deadline);
            }
            if self.settings.rules.doubleton_equalities {
                self.doubleton_equalities();
            }
            if self.settings.rules.short_equalities {
                self.short_equalities(deadline);
            }
            self.cleanup()?;
            tightened = self.propagate_bounds()?;
        }
        Ok(())
    }

    // Drain consequences even for size changes below the ordinary 5% cycle
    // threshold. Existing substitution limits still account for A and P fill.
    fn sparsify_cleanup(&mut self, deadline: Instant) -> Result<(), Certificate> {
        while Instant::now() < deadline {
            let before = self.revision;
            self.cleanup()?;
            if self.settings.rules.bound_propagation {
                self.propagate_bounds()?;
            }
            if self.settings.rules.singleton_columns {
                self.singleton_columns();
            }
            if self.settings.rules.implied_free_equalities {
                self.implied_free_equalities(deadline);
            }
            if self.settings.rules.doubleton_equalities {
                self.doubleton_equalities();
            }
            if self.settings.rules.short_equalities {
                self.short_equalities(deadline);
            }
            self.cleanup()?;
            if self.revision == before {
                break;
            }
        }
        Ok(())
    }

    /// Cleanup and substitution only, without propagation rounds.
    fn substitution_cleanup(&mut self, deadline: Instant) -> Result<(), Certificate> {
        while Instant::now() < deadline {
            let before = self.revision;
            self.cleanup()?;
            if self.settings.rules.singleton_columns {
                self.singleton_columns();
            }
            if self.settings.rules.implied_free_equalities {
                self.implied_free_equalities(deadline);
            }
            if self.settings.rules.doubleton_equalities {
                self.doubleton_equalities();
            }
            if self.settings.rules.short_equalities {
                self.short_equalities(deadline);
            }
            self.cleanup()?;
            if self.revision == before {
                break;
            }
        }
        Ok(())
    }

    fn work_size(&self) -> usize {
        // In a QP, trading fewer A entries for a much denser Hessian need not
        // be progress. Include P when measuring progress between phases and cycles.
        self.a.nnz() + self.objective.p.nnz()
    }
}

fn significant_progress(policy: Progress, before: usize, after: usize, changed: bool) -> bool {
    match policy {
        Progress::AnyChange => changed,
        Progress::Nonzeros { minimum_reduction } => {
            let threshold = if minimum_reduction.is_nan() {
                0.05
            } else {
                minimum_reduction.clamp(0.0, 1.0)
            };
            before > 0 && (after as f64) < (1.0 - threshold) * (before as f64)
        }
    }
}
