#pragma once
// Observations and counted work of a piecewise solve, independent of its recipe
// and controller. Factor aggregation is defined in piecewise_statistics.cpp.
#include "certify/chart_statistics.hpp"
#include "methods/piecewise/piecewise_work.hpp"
#include <array>
#include <cstdint>
#include <iterator>

namespace certpolysolve::detail {
struct PiecewiseRootStatistics {
    PiecewiseWork work;
    // The part of `work` done while a finishing cohort was being formed or
    // finished (its certificates charge the certificate kinds), so the
    // finisher's cost can be compared with its own timer.
    PiecewiseWork finishing_work;
    ChartCertificateStatistics certificate;
    uint64_t setup_ns = 0, construction_ns = 0, local_solve_ns = 0;
    uint64_t certification_ns = 0, deduplication_ns = 0;
    uint64_t rings = 0, models = 0, coefficients = 0, maximum_degree = 0;
    // Of the models, those built about another index than the band's lowest (middle_divisor).
    uint64_t divisor_models = 0;
    uint64_t goal_row_models = 0; // models of a ring whose rows went on toward the goal (divisor_goal_rows)
    // PiecewiseRootState::Impl::cluster_jets: the round's ends at which it acted and those of them after which
    // roots were still unfinished (its work was then added to a round that ran anyway); the seeds its search gave;
    // the models made from the input, at places and at owned roots, and the roots that got their final certificate
    // from each kind; and its time.
    uint64_t cluster_calls = 0, cluster_calls_unfinished = 0, cluster_seeds = 0;
    uint64_t cluster_jets = 0, cluster_owned_jets = 0, cluster_jet_roots = 0, cluster_owned_roots = 0, cluster_jet_ns = 0;
    uint64_t recenter_checks = 0, recenter_located = 0, recenter_levels = 0, recenter_roots = 0;
    // PiecewiseRootConfig::finisher_jet_order: the roots the finisher's linear certificate refused for its remainder
    // and tried on a longer model, and those it then proved.
    uint64_t finisher_jet_asked = 0, finisher_jet_proved = 0;
    // PiecewiseRootConfig::finisher_smaller_rectangle: the roots the linear certificate refused for its remainder
    // and tried on a smaller rectangle, and those it then proved.
    uint64_t finisher_smaller_asked = 0, finisher_smaller_proved = 0;
    // PiecewiseRootConfig::search_resume: the points the search's runs started from where an earlier run had left
    // them, and the points runs that their budget ended kept.
    uint64_t search_resumed_points = 0, search_kept_points = 0;
    // PiecewiseRootConfig::search_polygon_starts: the free points the search's runs started on the Newton polygon's
    // circles.
    uint64_t search_polygon_points = 0;
    uint64_t proposals = 0, certificates = 0, duplicates = 0, rounds = 0;
    uint64_t overlap_attempts = 0, overlap_identified = 0, overlap_resolved = 0;
    uint64_t cluster_certificate_attempts = 0, cluster_certificate_proofs = 0;
    uint64_t unproved_seeds_retained = 0;
    uint64_t model_bits = 0, arithmetic_bits = 0, fft_transforms = 0;
    uint64_t guards = 0, guard_attempts = 0, retired_points = 0;
    uint64_t model_limited = 0, rounding_limited = 0, candidate_limited = 0;
    uint64_t seed_guards = 0, seed_retired = 0, seed_rejected = 0;
    uint64_t skipped_models = 0, storage_refusals = 0, axis_gap_failures = 0, axis_undecided = 0, axis_unrefined = 0, axis_sign_conflicts = 0;
    // Coefficient exponents beyond the envelope's working range (|height| >
    // 2^50, so index x height products stay exact): a refusal of the input.
    uint64_t range_refusals = 0;
    uint64_t accepted_moves = 0, reseeded_models = 0, local_counts = 0;
    uint64_t batches = 0;
    uint64_t machine_ns = 0, polish_ns = 0, seed_certificate_ns = 0, final_certificate_ns = 0;
    uint64_t one_root_models = 0, other_counted_models = 0;
    uint64_t machine_sweeps = 0, machine_points = 0, reused_guards = 0;
    // Points the charts' binary64 iterations started (machine_points counts the ones they kept).
    uint64_t machine_seeds = 0;
    uint64_t excluded_charts = 0;
    uint64_t local_count_ns = 0;
    uint64_t unsettled_points = 0;
    uint64_t polish_points = 0, polish_evaluations = 0, polish_model_stops = 0;
    uint64_t polish_rounding_stops = 0, polish_step_stops = 0, polish_reused = 0;
    uint64_t polish_local_bounds = 0, model_stopped_candidates = 0;
    uint64_t polish_bounds_skipped = 0;
    uint64_t polish_evaluation_ns = 0, polish_error_bound_ns = 0, diagnostic_ns = 0;
    uint64_t construction_units = 0;
    uint64_t finisher_ns = 0, finisher_admission_ns = 0, finisher_evaluations = 0, finisher_terms = 0;
    uint64_t finisher_preparation_ns = 0;
    uint64_t finisher_block_evaluations = 0;
    uint64_t finisher_attempts = 0, finisher_certificates = 0, finisher_refusals = 0;
    // The finisher's compensated tier (PiecewiseRootConfig::finisher_binary64): the owned roots it was asked for,
    // its tries (each a few binary64 passes over the coefficients), the certificates it proved, those of them
    // admitted for their owners, its time (without its preparation, which finisher_preparation_ns holds), and the
    // points whose first evaluation was made ahead with a group's (some never asked for: an owner that left).
    uint64_t finisher_binary64_asked = 0, finisher_binary64_tries = 0, finisher_binary64_proved = 0;
    uint64_t finisher_binary64_certificates = 0, finisher_binary64_ns = 0, finisher_binary64_ahead = 0;
    // The groups those evaluations made ahead were made in: one call of the tier's kernel, which takes its points
    // four at a time, for the points of a look-ahead that are the same tier's (a window's cell, or the whole
    // polynomial).
    uint64_t finisher_binary64_groups = 0;
    // Owner turns the tier was not asked on because it gave nothing at that very point before (advance_finisher).
    uint64_t finisher_binary64_known = 0;
    // Owners the tier left that a cohort's ball path did not take: its estimate refused the pass, or it could not
    // move the owner before at this precision (advance_finisher); and the times the ball path's pass found it could
    // not move an owner.
    uint64_t finisher_ball_passed_over = 0, finisher_ball_stalled = 0;
    // The tier on windows of terms (PiecewiseRootConfig::finisher_windows): the cells prepared, and the proofs the
    // tier made that did not become certificates (the disk its test used may leave the cell, or the rectangle's
    // way back fails its check).
    uint64_t finisher_window_cells = 0, finisher_window_withheld = 0;
    uint64_t whole_range_refusals = 0, ball_window_queries = 0, ball_window_attempts = 0;
    uint64_t ball_window_admitted = 0, ball_window_closed = 0, ball_window_price_refusals = 0;
    // The finisher's cohorts formed at a round's end (PiecewiseRootConfig::finisher_round_end).
    uint64_t finisher_round_end_cohorts = 0;
    uint64_t reflected_roots = 0, symmetry_skipped_models = 0;
    uint64_t recovery_rounds = 0, repeated_recoveries_avoided = 0;
    uint64_t stationary_rounds = 0;
    uint64_t predicted_rungs_skipped = 0;
    uint64_t regime_exits = 0;
    // Of those, the exits at a round that covered no new root (PiecewiseRootConfig::stall_exit).
    uint64_t stall_exits = 0;
    // Deflated discovery (PiecewiseRootConfig::deflated_discovery): stalled
    // rounds that ran it, the free points' sweeps, the seeds it added.
    uint64_t deflation_rounds = 0, deflation_sweeps = 0, deflation_seeds = 0, deflation_ns = 0;
    // The certificate attempt before piecewise (PiecewiseRootConfig): made,
    // and finished the solve.
    uint64_t certificate_attempts = 0, certificate_attempt_finishes = 0;
    uint64_t candidate_improvements = 0;
    uint64_t preprocessing_ns = 0, prepared_factors = 0, preprocessing_limited = 0;
    uint64_t coefficient_preparation_ns = 0, taylor_rows_ns = 0, fft_setup_ns = 0;
    uint64_t fft_execution_ns = 0, model_assembly_ns = 0;
    // Transforms the fixed-point transform delivered and declined (a declined one is a ball transform), and its
    // time: conversion, butterflies and enclosure.
    uint64_t fft_fixed_accepted = 0, fft_fixed_declined = 0, fft_fixed_ns = 0;
    uint64_t ownership_ns = 0, ownership_reuses = 0, ownership_conflicts = 0;
    uint64_t ownership_escapes = 0, owned_proposals_retired = 0, counted_discovery_retired = 0;
    // Fresh proposals dropped before polishing as copies of a held root (counted in retired_points or
    // owned_proposals_retired as well).
    uint64_t unpolished_copies = 0;
    // Carried candidates dropped from the pool as copies of a root already held (PiecewiseRootConfig::drop_held_copies).
    uint64_t held_copies_dropped = 0;
    uint64_t discovery_count = 0, final_accurate_count = 0;
    uint64_t core_proposal_models = 0, core_proposal_setup_ns = 0;
    // The small-factor finisher: the paid offers, the missing copies at the last one and the copies it recovered,
    // and over all offers the public work units, original-polynomial values and visits to held boxes.
    uint64_t residual_missing = 0, residual_certified = 0, residual_units = 0;
    uint64_t residual_original_values = 0, residual_owner_visits = 0, residual_offers = 0;
    PiecewiseRootStatistics &operator+=(const PiecewiseRootStatistics &);
};

// Factor aggregation adds ordinary counters and takes maxima. These descriptions
// live beside their type so a new scalar field requires an explicit classification.
namespace statistics {
inline constexpr uint64_t PiecewiseRootStatistics::*piecewise_sum_fields[] = {
    &PiecewiseRootStatistics::cluster_certificate_attempts,
    &PiecewiseRootStatistics::cluster_certificate_proofs,
    &PiecewiseRootStatistics::core_proposal_models,
    &PiecewiseRootStatistics::core_proposal_setup_ns,
    &PiecewiseRootStatistics::polish_evaluation_ns,
    &PiecewiseRootStatistics::polish_error_bound_ns,
    &PiecewiseRootStatistics::diagnostic_ns,
    &PiecewiseRootStatistics::polish_bounds_skipped,
    &PiecewiseRootStatistics::fft_fixed_accepted,
    &PiecewiseRootStatistics::fft_fixed_declined,
    &PiecewiseRootStatistics::fft_fixed_ns,
    &PiecewiseRootStatistics::setup_ns,
    &PiecewiseRootStatistics::construction_ns,
    &PiecewiseRootStatistics::local_solve_ns,
    &PiecewiseRootStatistics::certification_ns,
    &PiecewiseRootStatistics::deduplication_ns,
    &PiecewiseRootStatistics::rings,
    &PiecewiseRootStatistics::models,
    &PiecewiseRootStatistics::coefficients,
    &PiecewiseRootStatistics::divisor_models,
    &PiecewiseRootStatistics::goal_row_models,
    &PiecewiseRootStatistics::cluster_calls,
    &PiecewiseRootStatistics::cluster_calls_unfinished,
    &PiecewiseRootStatistics::cluster_seeds,
    &PiecewiseRootStatistics::cluster_jets,
    &PiecewiseRootStatistics::cluster_owned_jets,
    &PiecewiseRootStatistics::cluster_jet_roots,
    &PiecewiseRootStatistics::cluster_owned_roots,
    &PiecewiseRootStatistics::cluster_jet_ns,
    &PiecewiseRootStatistics::recenter_checks,
    &PiecewiseRootStatistics::recenter_located,
    &PiecewiseRootStatistics::recenter_levels,
    &PiecewiseRootStatistics::recenter_roots,
    &PiecewiseRootStatistics::residual_missing,
    &PiecewiseRootStatistics::residual_certified,
    &PiecewiseRootStatistics::residual_units,
    &PiecewiseRootStatistics::residual_original_values,
    &PiecewiseRootStatistics::residual_owner_visits,
    &PiecewiseRootStatistics::residual_offers,
    &PiecewiseRootStatistics::finisher_jet_asked,
    &PiecewiseRootStatistics::finisher_jet_proved,
    &PiecewiseRootStatistics::finisher_smaller_asked,
    &PiecewiseRootStatistics::finisher_smaller_proved,
    &PiecewiseRootStatistics::search_resumed_points,
    &PiecewiseRootStatistics::search_kept_points,
    &PiecewiseRootStatistics::search_polygon_points,
    &PiecewiseRootStatistics::proposals,
    &PiecewiseRootStatistics::certificates,
    &PiecewiseRootStatistics::duplicates,
    &PiecewiseRootStatistics::rounds,
    &PiecewiseRootStatistics::fft_transforms,
    &PiecewiseRootStatistics::guards,
    &PiecewiseRootStatistics::guard_attempts,
    &PiecewiseRootStatistics::retired_points,
    &PiecewiseRootStatistics::model_limited,
    &PiecewiseRootStatistics::rounding_limited,
    &PiecewiseRootStatistics::candidate_limited,
    &PiecewiseRootStatistics::seed_guards,
    &PiecewiseRootStatistics::seed_retired,
    &PiecewiseRootStatistics::seed_rejected,
    &PiecewiseRootStatistics::skipped_models,
    &PiecewiseRootStatistics::storage_refusals,
    &PiecewiseRootStatistics::range_refusals,
    &PiecewiseRootStatistics::accepted_moves,
    &PiecewiseRootStatistics::reseeded_models,
    &PiecewiseRootStatistics::local_counts,
    &PiecewiseRootStatistics::batches,
    &PiecewiseRootStatistics::machine_ns,
    &PiecewiseRootStatistics::polish_ns,
    &PiecewiseRootStatistics::seed_certificate_ns,
    &PiecewiseRootStatistics::final_certificate_ns,
    &PiecewiseRootStatistics::one_root_models,
    &PiecewiseRootStatistics::other_counted_models,
    &PiecewiseRootStatistics::machine_sweeps,
    &PiecewiseRootStatistics::machine_seeds,
    &PiecewiseRootStatistics::machine_points,
    &PiecewiseRootStatistics::excluded_charts,
    &PiecewiseRootStatistics::reused_guards,
    &PiecewiseRootStatistics::local_count_ns,
    &PiecewiseRootStatistics::unsettled_points,
    &PiecewiseRootStatistics::polish_points,
    &PiecewiseRootStatistics::polish_evaluations,
    &PiecewiseRootStatistics::polish_model_stops,
    &PiecewiseRootStatistics::polish_rounding_stops,
    &PiecewiseRootStatistics::polish_step_stops,
    &PiecewiseRootStatistics::polish_reused,
    &PiecewiseRootStatistics::polish_local_bounds,
    &PiecewiseRootStatistics::model_stopped_candidates,
    &PiecewiseRootStatistics::construction_units,
    &PiecewiseRootStatistics::finisher_ns,
    &PiecewiseRootStatistics::finisher_admission_ns,
    &PiecewiseRootStatistics::finisher_preparation_ns,
    &PiecewiseRootStatistics::finisher_evaluations,
    &PiecewiseRootStatistics::finisher_block_evaluations,
    &PiecewiseRootStatistics::finisher_terms,
    &PiecewiseRootStatistics::finisher_attempts,
    &PiecewiseRootStatistics::finisher_certificates,
    &PiecewiseRootStatistics::finisher_refusals,
    &PiecewiseRootStatistics::finisher_binary64_asked,
    &PiecewiseRootStatistics::finisher_binary64_tries,
    &PiecewiseRootStatistics::finisher_binary64_proved,
    &PiecewiseRootStatistics::finisher_binary64_certificates,
    &PiecewiseRootStatistics::finisher_binary64_ns,
    &PiecewiseRootStatistics::finisher_binary64_ahead,
    &PiecewiseRootStatistics::finisher_binary64_groups,
    &PiecewiseRootStatistics::finisher_binary64_known,
    &PiecewiseRootStatistics::finisher_ball_passed_over,
    &PiecewiseRootStatistics::finisher_ball_stalled,
    &PiecewiseRootStatistics::finisher_window_cells,
    &PiecewiseRootStatistics::finisher_window_withheld,
    &PiecewiseRootStatistics::whole_range_refusals,
    &PiecewiseRootStatistics::ball_window_queries,
    &PiecewiseRootStatistics::ball_window_attempts,
    &PiecewiseRootStatistics::ball_window_admitted,
    &PiecewiseRootStatistics::ball_window_closed,
    &PiecewiseRootStatistics::ball_window_price_refusals,
    &PiecewiseRootStatistics::finisher_round_end_cohorts,
    &PiecewiseRootStatistics::reflected_roots,
    &PiecewiseRootStatistics::symmetry_skipped_models,
    &PiecewiseRootStatistics::recovery_rounds,
    &PiecewiseRootStatistics::repeated_recoveries_avoided,
    &PiecewiseRootStatistics::stationary_rounds,
    &PiecewiseRootStatistics::overlap_attempts,
    &PiecewiseRootStatistics::overlap_identified,
    &PiecewiseRootStatistics::overlap_resolved,
    &PiecewiseRootStatistics::unproved_seeds_retained,
    &PiecewiseRootStatistics::candidate_improvements,
    &PiecewiseRootStatistics::preprocessing_ns,
    &PiecewiseRootStatistics::prepared_factors,
    &PiecewiseRootStatistics::preprocessing_limited,
    &PiecewiseRootStatistics::coefficient_preparation_ns,
    &PiecewiseRootStatistics::taylor_rows_ns,
    &PiecewiseRootStatistics::fft_setup_ns,
    &PiecewiseRootStatistics::fft_execution_ns,
    &PiecewiseRootStatistics::model_assembly_ns,
    &PiecewiseRootStatistics::ownership_ns,
    &PiecewiseRootStatistics::ownership_reuses,
    &PiecewiseRootStatistics::ownership_conflicts,
    &PiecewiseRootStatistics::ownership_escapes,
    &PiecewiseRootStatistics::owned_proposals_retired,
    &PiecewiseRootStatistics::unpolished_copies,
    &PiecewiseRootStatistics::held_copies_dropped,
    &PiecewiseRootStatistics::counted_discovery_retired,
    &PiecewiseRootStatistics::discovery_count,
    &PiecewiseRootStatistics::final_accurate_count,
    &PiecewiseRootStatistics::regime_exits,
    &PiecewiseRootStatistics::stall_exits,
    &PiecewiseRootStatistics::deflation_rounds,
    &PiecewiseRootStatistics::deflation_sweeps,
    &PiecewiseRootStatistics::deflation_seeds,
    &PiecewiseRootStatistics::deflation_ns,
    &PiecewiseRootStatistics::certificate_attempts,
    &PiecewiseRootStatistics::certificate_attempt_finishes,
};
inline constexpr uint64_t PiecewiseRootStatistics::*piecewise_max_fields[] = {
    &PiecewiseRootStatistics::maximum_degree,
    &PiecewiseRootStatistics::model_bits,
    &PiecewiseRootStatistics::arithmetic_bits,
};
// These diagnostics have not participated in factor aggregation. Extending their
// reporting is a separate behavior change; the current round's histogram is local too.
inline constexpr uint64_t PiecewiseRootStatistics::*piecewise_local_fields[] = {
    &PiecewiseRootStatistics::axis_gap_failures,
    &PiecewiseRootStatistics::axis_undecided,
    &PiecewiseRootStatistics::axis_unrefined,
    &PiecewiseRootStatistics::axis_sign_conflicts,
    &PiecewiseRootStatistics::predicted_rungs_skipped,
};
static_assert(sizeof(PiecewiseRootStatistics) == 2 * sizeof(PiecewiseWork) + sizeof(ChartCertificateStatistics) +
    (std::size(piecewise_sum_fields) + std::size(piecewise_max_fields) + std::size(piecewise_local_fields)) * sizeof(uint64_t));
} // namespace statistics

} // namespace certpolysolve::detail
