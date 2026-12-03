// Passive piecewise proof reuse. Nothing in this file writes numerical or
// factor state: it runs after the ordinary solve has finished, on its returned
// value. The capsule's producer binds the exact decomposition to the original
// input which SolveState took from that SAME capsule. No attribution to the
// global preparation's (possibly different) factors is needed or permitted.
#include "certify/count_closed_cover.hpp"
#include "certify/factor_cover.hpp"
#include "certify/power_cover.hpp"
#include "core/resource_limits.hpp"
#include "core/telemetry.hpp"
#include "solve/solve_state_impl.hpp"
#include <algorithm>

namespace certpolysolve::detail {
namespace {
// Nominal copy/construction storage, not allocator/RSS accounting. A Root
// owns six arfs (two midpoints, four ends), two magnitudes, and a label. Account
// each stored mantissa and exponent instead of expanding a compact exponent.
uint64_t stored_root_bytes(const Root &root) {
    uint64_t bytes = resources::add(sizeof(Root), root.certificate.size() + 1);
    const auto add_float = [&](arf_srcptr x) {
        const uint64_t bits = resources::add(resources::nonnegative(arf_bits(x)), fmpz_bits(ARF_EXPREF(x)));
        bytes = resources::add(bytes, resources::add(bits / 8, 2));
    };
    for (const auto &e : root.endpoints)
        add_float(e.value());
    add_float(arb_midref(acb_realref(root.box.value())));
    add_float(arb_midref(acb_imagref(root.box.value())));
    for (const auto *part : {acb_realref(root.box.value()), acb_imagref(root.box.value())})
        bytes = resources::add(bytes, resources::add(fmpz_bits(MAG_EXPREF(arb_radref(part))) / 8, 1));
    return bytes;
}
bool valid_product(uint64_t value, uint64_t multiplier, uint64_t degree) {
    return multiplier && value <= degree / multiplier;
}
} // namespace

void SolveState::Impl::publish_handoff_certificates(cps_result &answer, const cps_options &o) {
    StageTimer timer(answer.statistics.coverage_validation_ns);
    auto &s = handoff_statistics.publication;
    const auto describe = [&] {
        answer.diagnostics +=
            "; piecewise-proof-publication previous=" + std::to_string(s.previous_retained) +
            " previous-goal-refused=" + std::to_string(s.previous_goal_refused) +
            " sources=" + std::to_string(s.sources) + " refused=" + std::to_string(s.refused_sources) +
            " lower-regions=" + std::to_string(s.mapped_regions) + " power-images=" + std::to_string(s.power_images) +
            " closed=" + std::to_string(s.closed_components) + " reused=" + std::to_string(s.reused_regions) +
            " unclosed=" + std::to_string(s.unclosed_components) +
            " endpoint-comparisons=" + std::to_string(s.endpoint_comparisons) +
            " containment-tests=" + std::to_string(s.containment_tests) +
            " temporary-estimate=" + std::to_string(s.temporary_estimate) +
            " storage-refused=" + std::to_string(s.storage_refused) + " cancelled=" + std::to_string(s.cancelled);
    };
    // A successful ordinary solve is returned byte-for-byte apart from this
    // diagnostic and publication time. No new mapping or endpoint sweep runs.
    if (answer.goal_met || o.real_only || answer.degree <= 0 ||
        (answer.termination != CPS_PRECISION_LIMIT && answer.termination != CPS_WORK_LIMIT &&
         answer.termination != CPS_CANCELLED)) {
        describe();
        return;
    }
    const auto poll = [&] {
        if (s.cancelled)
            return true;
        if (answer.termination == CPS_CANCELLED || cancel_observed || o.cancelled()) {
            s.cancelled = true;
            answer.termination = CPS_CANCELLED;
            answer.progress.stop_reason = CPS_STOP_CANCELLED;
            answer.goal_met = false;
        }
        return s.cancelled;
    };
    poll();
    auto &previous = *handoff_previous;
    // Retaining an already published original-source cover needs neither
    // factor matching nor a new power map. It is allowed on cancellation and
    // zero work, but cancellation never becomes goal success.
    const auto proof_precision = std::max<uint64_t>({64, answer.work_bits, previous.work_bits});
    const auto precision = static_cast<slong>(std::max<uint64_t>(2, std::min(o.max_work_bits, proof_precision)));
    const auto counted = [&](const std::vector<Root> &roots) {
        uint64_t total = 0;
        for (const auto &root : roots) {
            if (!root.count || !acb_is_finite(root.box.value()))
                return UINT64_MAX;
            total = resources::add(total, root.count);
        }
        return total;
    };
    const auto old_count = counted(previous.roots);
    const auto current_count = counted(answer.roots);
    const auto degree = static_cast<uint64_t>(answer.degree);
    const bool valid_previous = previous.degree == answer.degree && old_count && old_count <= degree &&
                                (!previous.complete || old_count == degree);
    const bool better_previous =
        previous.complete ? !answer.complete || prefer_cover(previous.roots, answer.roots, precision)
                          : !answer.complete &&
                                (old_count > current_count ||
                                 (old_count == current_count && prefer_cover(previous.roots, answer.roots, precision)));
    // prefer_cover ranks structure before width. It can prefer more old loose
    // regions while discarding a newly accurate one elsewhere. Preserve that
    // attained goal with a linear sufficient condition; later count closure
    // handles safe local improvements without whole-cover replacement.
    s.previous_goal_refused = valid_previous && better_previous &&
                              !preserves_goal_regions(previous.roots, previous.complete, answer.roots, o, precision);
    if (valid_previous && better_previous && !s.previous_goal_refused) {
        answer.roots = std::move(previous.roots);
        answer.complete = previous.complete;
        // SolveState is one-shot, but a consumed snapshot must not keep an
        // empty vector labelled complete if that lifecycle ever changes.
        previous.complete = previous.goal_met = false;
        answer.work_bits = std::max(answer.work_bits, previous.work_bits);
        answer.progress.max_outer_bits = std::max(answer.progress.max_outer_bits, answer.work_bits);
        s.previous_retained = true;
    }
    const auto judge = [&] {
        if (poll())
            return;
        answer.goal_met =
            answer.complete && std::all_of(answer.roots.begin(), answer.roots.end(),
                                           [&](const Root &root) { return meets_goal(root, o, precision); });
        if (answer.goal_met) {
            answer.termination = CPS_SUCCESS;
            answer.progress.stop_reason = CPS_STOP_NONE;
            // The progress the global solve left describes its own stop: a met goal has nothing pending (as the
            // prepared route reports; review of 29 November 2026, L1).
            answer.progress.pending_components = 0;
            answer.progress.min_pending_bits = answer.progress.max_pending_bits = 0;
            for (auto &component : answer.components)
                component.state = CPS_COMPONENT_FINISHED;
        }
    };
    if (s.previous_retained)
        judge();
    if (answer.goal_met || !o.work_units || poll() || !answer.complete || handoff_factors.empty()) {
        describe();
        return;
    }

    // Admission precedes copies, branch images and the containment sweep.
    // Like ordinary stop-cover publication, this is output work after the
    // soft controller limit, not another numerical controller action. There
    // is no exact coefficient algebra or exact_operations allowance to renew.
    uint64_t regions = source_structure ? (source_structure->start != 0) : 0;
    uint64_t root_bytes = resources::multiply(regions, sizeof(Root));
    for (const auto &leaf : handoff_factors) {
        if (poll()) {
            describe();
            return;
        }
        const auto map_precision = std::min(o.max_work_bits, std::max<uint64_t>(64, leaf.precision));
        regions = resources::add(regions, resources::multiply(leaf.retained.size(), leaf.power));
        for (const auto &root : leaf.retained) {
            // Mapped arfs need at most the old stored representation plus
            // six new map-precision mantissas; identity maps copy only the
            // existing values. The label gains map and closure provenance.
            auto bytes = stored_root_bytes(root);
            if (leaf.power > 1)
                bytes = resources::add(bytes, resources::multiply(6, map_precision / 8 + 1));
            bytes = resources::add(bytes, sizeof("exact-power-composition;original-source count closure"));
            root_bytes = resources::add(root_bytes, resources::multiply(bytes, leaf.power));
        }
    }
    uint64_t base_bytes = 0;
    for (const auto &root : answer.roots)
        base_bytes = resources::add(base_bytes, stored_root_bytes(root));
    const auto cells = resources::add(answer.roots.size(), regions);
    // Three root copies cover lower evidence, one current group and proposed
    // output. Two events (six pointer-sized slots), a tree node/key (six),
    // group vector (three), count (at most two) and member id (one) need at
    // most eighteen slots on 32/64-bit hosts; round to twenty for metadata.
    // Base copies are counted independently. These remain stage estimates.
    constexpr uint64_t geometry_slots_per_region = 20;
    s.temporary_estimate = resources::add(
        resources::multiply(3, root_bytes),
        resources::add(base_bytes, resources::multiply(geometry_slots_per_region * sizeof(void *), cells)));
    if (regions == UINT64_MAX || cells > o.live_cells ||
        !resources::storage_fits(s.temporary_estimate, o.temporary_bytes) ||
        regions > std::vector<RootCountLowerBound>{}.max_size()) {
        s.storage_refused = true;
        describe();
        return;
    }
    std::vector<RootCountLowerBound> lower;
    lower.reserve(static_cast<size_t>(regions));
    if (source_structure && source_structure->start)
        lower.push_back({exact_zero_point(source_structure->start)});
    for (const auto &leaf : handoff_factors) {
        if (poll()) {
            describe();
            return;
        }
        ++s.sources;
        // The private producer supplied p(x)=c*x^s*product(q_j(x^k_j)^m_j).
        // A q_j proof therefore supplies at least its mapped count in p.
        // Widening a branch rectangle can add other roots: never publish a
        // lifted partial set as exact merely because the factor was exact.
        std::vector<Root> admitted, mapped;
        if (!leaf.power || leaf.power > static_cast<ulong>(WORD_MAX / 2) || !leaf.multiplicity) {
            ++s.refused_sources;
            continue;
        }
        for (const auto &root : leaf.retained) {
            if (poll()) {
                describe();
                return;
            }
            if (!root.count || !acb_is_finite(root.box.value()) ||
                !valid_product(root.count, leaf.multiplicity, degree) ||
                !valid_product(root.multiplicity, leaf.multiplicity, degree) ||
                (leaf.power > 1 && acb_contains_zero(root.box.value())))
                continue;
            admitted.push_back(root);
        }
        if (admitted.empty() || !o.max_work_bits) {
            ++s.refused_sources;
            continue;
        }
        const auto map_precision =
            static_cast<slong>(std::min(o.max_work_bits, std::max<uint64_t>(64, leaf.precision)));
        if (!lift_power_cover(mapped, admitted, leaf.power, map_precision)) {
            ++s.refused_sources;
            continue;
        }
        if (leaf.power > 1) {
            s.power_images += mapped.size();
            answer.work_bits = std::max(answer.work_bits, static_cast<uint64_t>(map_precision));
            answer.progress.max_outer_bits = std::max(answer.progress.max_outer_bits, answer.work_bits);
        }
        for (auto &root : mapped) {
            root.count *= leaf.multiplicity;
            root.multiplicity *= leaf.multiplicity;
            lower.push_back({std::move(root)});
        }
    }
    s.mapped_regions = lower.size();
    CountClosureWork work;
    auto proposed = close_counted_components(answer.roots, lower, precision, o, work);
    s.endpoint_comparisons += work.endpoint_comparisons;
    s.containment_tests += work.containment_tests;
    s.unclosed_components += work.unclosed_components;
    if (work.cancelled) {
        s.cancelled = true;
        answer.termination = CPS_CANCELLED;
        answer.progress.stop_reason = CPS_STOP_CANCELLED;
    }
    if (proposed && !poll()) {
        if (source_structure && source_structure->real)
            prove_real_by_reflection(*proposed, precision, true);
        if (!poll()) {
            answer.roots = std::move(*proposed);
            s.closed_components += work.closed_components;
            s.reused_regions += work.reused_regions;
            judge();
            sort_roots(answer.roots);
        }
    }
    describe();
}
} // namespace certpolysolve::detail
