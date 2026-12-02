#include "methods/piecewise/piecewise_state.hpp"
#include "core/statistics_accumulation.hpp"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace certpolysolve::detail {
bool PiecewiseRootState::Impl::residual_due() const {
    if (!config.residual_finisher || finished()) return false;
    const uint64_t missing = static_cast<uint64_t>(degree) - covered;
    if (missing == residual_grouped_missing) return false;
    return !residual_offered || missing != residual_offered_missing ||
           result.progress.work_units_this_call >= 2 * residual_offered_units;
}

PiecewiseRootState::Impl::RoundStep PiecewiseRootState::Impl::finish_residual(const cps_options &o) {
    // The already published goal boxes account for N-k copies of this source (on real coefficients, with the
    // reflected copies). Factored and supplied-point problems have their own geometry and work allowances.
    if (config.axis_only || supplied || zeros || length != input.coefficients.size() || !ownership ||
        !piecewise_residual_eligible(o, static_cast<uint64_t>(degree), covered))
        return RoundStep::Continue;

    auto trial = config.residual_finisher(input, result.roots, index, o, covered, result.progress.work_units_this_call);
    if (trial.units) {
        residual_offered = true;
        residual_offered_missing = static_cast<uint64_t>(degree) - covered;
        residual_offered_units = result.progress.work_units_this_call + trial.units;
        ++stats.residual_offers;
        if (trial.grouped) residual_grouped_missing = residual_offered_missing;
        stats.residual_missing = residual_offered_missing;
        stats.residual_certified = trial.additions.empty() ? 0 : stats.residual_missing;
        stats.residual_units = resources::add(stats.residual_units, trial.units);
        stats.residual_original_values = resources::add(stats.residual_original_values, trial.original_values);
        stats.residual_owner_visits = resources::add(stats.residual_owner_visits, trial.owner_visits);
    }
    result.progress.work_units_this_call += trial.units;
    result.statistics_v2.work_units = resources::add(result.statistics_v2.work_units, trial.units);
    stats.work.walk += static_cast<double>(trial.metadata_visits);
    statistics::add_saturating(result.statistics_v3, trial.work, statistics::candidate_fields);
    result.progress.max_outer_bits = std::max(result.progress.max_outer_bits, static_cast<uint64_t>(trial.highest));
    // Nothing published: the round's bookkeeping goes on as after any round (a cancellation stops the solve at the
    // next poll), so a resumed call starts its next round as it would have.
    if (trial.additions.empty()) return RoundStep::Continue;

    // The service checked the complete batch for width, count and disjointness on this
    // input. A token arriving during individual refinement still permits publishing that batch.
    result.roots.reserve(result.roots.size() + trial.additions.size());
    for (auto &proof : trial.additions) publish_disjoint_goal_root(std::move(proof));
    if (!finished()) throw std::logic_error("the small-factor certificate did not cover the missing degree");
    result.work_bits = std::max(result.work_bits, static_cast<uint64_t>(trial.highest));
    return trial.cancelled_after_count || o.cancelled() ? RoundStep::CancelledAfterCount : RoundStep::Stop;
}
} // namespace certpolysolve::detail
