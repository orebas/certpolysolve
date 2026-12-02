#include "solve/piecewise_residual_finisher.hpp"
#include "certify/count_closed_cover.hpp"
#include "core/cover.hpp"
#include "core/query.hpp"
#include "core/statistics_accumulation.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include "input/secular/secular.hpp"
#include "methods/piecewise/piecewise_residual_source.hpp"
#include "methods/secular/secular_refinement.hpp"
#include "solve/solve_state.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <utility>

namespace certpolysolve::detail {
namespace {
using Poles = std::vector<ComplexBall>;

bool write_dyadic(fmpq_t output, arf_srcptr value, uint64_t &storage) {
    if (!arf_is_finite(value)) return false;
    Number number;
    arf_get_fmpz_2exp(fmpq_numref(number.significand.value()), number.exponent.value(), value);
    return number.rational_with_budget(output, storage, true);
}

bool write_midpoint(GaussianRational &output, const acb_t value, uint64_t &storage) {
    return write_dyadic(output.real.value(), arb_midref(acb_realref(value)), storage) &&
           write_dyadic(output.imag.value(), arb_midref(acb_imagref(value)), storage);
}

bool distinct(const Poles &poles) {
    for (size_t i = 0; i < poles.size(); ++i)
        for (size_t j = 0; j < i; ++j)
            if (acb_equal(poles[i].value(), poles[j].value())) return false;
    return true;
}

// The roots of the midpoint secular input serve only as interpolation nodes.
// For a counted box, spread its copies symmetrically along the real direction
// inside one box-radius scale, with at least a target-relative scale at zero width.
void append_midpoints(Poles &next, const Root &root, slong bits, slong target) {
    ComplexBall center;
    acb_get_mid(center.value(), root.box.value());
    if (root.count == 1) {
        next.push_back(std::move(center));
        return;
    }
    Magnitude step;
    acb_get_mag(step.value(), center.value());
    if (mag_is_zero(step.value())) mag_one(step.value());
    mag_mul_2exp_si(step.value(), step.value(), -target);
    mag_max(step.value(), step.value(), arb_radref(acb_realref(root.box.value())));
    mag_max(step.value(), step.value(), arb_radref(acb_imagref(root.box.value())));
    mag_mul_2exp_si(step.value(), step.value(), -static_cast<slong>(std::bit_width(root.count) + 2));
    Float positive;
    arf_set_mag(positive.value(), step.value());
    const slong copies = static_cast<slong>(root.count);
    RealBall offset;
    for (slong i = 0; i < copies; ++i) {
        auto &node = next.emplace_back(center);
        arb_set_arf(offset.value(), positive.value());
        arb_mul_si(offset.value(), offset.value(), 2 * i + 1 - copies, bits);
        arb_add(acb_realref(node.value()), acb_realref(node.value()), offset.value(), bits);
        acb_get_mid(node.value(), node.value());
    }
}

Poles nearby_proposals(const Poles &nodes, const Poles &residues, const cps_options &options,
                       slong bits, uint64_t &remaining, CandidateStatistics &work) {
    if (!resources::charge(remaining, 1)) return {};
    // Four dyadic scalars per term, each allowed four precisions of rational storage.
    const size_t k = nodes.size();
    uint64_t storage = std::min(options.exact_storage_limit(), 16 * k * static_cast<uint64_t>(bits));
    cps_secular input;
    Poles next;
    for (size_t i = 0; i < k; ++i) {
        SecularTerm term;
        if (!write_midpoint(term.residue, residues[i].value(), storage)) return {};
        if (term.residue.zero()) {
            // This pole is a root of the nearby numerator. Only a new original
            // evaluation can decide whether it is also a useful source proposal.
            next.push_back(nodes[i]);
            continue;
        }
        if (!write_midpoint(term.pole, nodes[i].value(), storage)) return {};
        input.terms.push_back(std::move(term));
    }
    if (input.terms.empty()) return {};

    auto child = options;
    child.method = CPS_METHOD_AUTO;
    // Extra precision resolves the k-scaled secular inclusion disks, with an
    // eight-bit guard. Allow at most 4k² child work units, with a floor of
    // 32 for setup and short solves, and never exceed the parent balance.
    child.bits = options.bits + static_cast<uint64_t>(std::bit_width(k - 1)) + 8;
    child.max_work_bits = static_cast<uint64_t>(bits);
    child.work_units_default = false;
    child.work_units = std::min({remaining, options.work_units, std::max<uint64_t>(32, 4 * k * k)});
    if (child.bits > child.max_work_bits || !child.work_units) return {};
    SessionState session(input);
    auto answer = session.advance(&child);
    const auto charged = answer.statistics_v2.work_units;
    if (charged != answer.progress.work_units_this_call || charged > child.work_units ||
        !resources::charge(remaining, charged))
        throw std::logic_error("nearby secular solve exceeded its residual work allowance");
    statistics::add_saturating(work, answer.statistics_v3, statistics::candidate_fields);
    if (!answer.complete || options.cancelled()) return {};
    for (const auto &root : answer.roots) {
        if (!root.count || root.count > k - next.size() || !acb_is_finite(root.box.value())) return {};
        append_midpoints(next, root, bits, static_cast<slong>(child.bits));
    }
    if (next.size() != k || !distinct(next)) return {};
    return next;
}

struct ResidualStage {
    std::vector<Root> cover;
    Poles poles;
    unsigned generations = 0;
};

// All borrows belong to this synchronous call. Only a complete original-source
// residual cover and its work leave it; poles and residues never enter the ledger.
struct ResidualTrial {
    const DensePolynomial &p;
    const std::vector<Root> &held;
    const RootIndex &index;
    uint64_t missing, remaining;
    PiecewiseResidualResult &result;
    PiecewiseResidualSourceWork physical{};
    // The last proposals of a stage that ended without a cover: the next stage's starting points (the residues are
    // regenerated at its precision). On three first-round deficits of 16, 15 and 13 (29 November 2026, from the
    // saved checkpoints) this halved the 768-bit generations and saved 30% of the regenerated values.
    Poles carried{};

    ResidualStage stage(const cps_options &o, slong bits, unsigned limit, Poles nodes = {}) {
        // A first certificate needs k units for the poles, one for its source,
        // and k for the first generation. A shorter balance cannot produce it.
        if (remaining < 2 * missing + 1) return {};
        // Even an exact saved set pays k units for acquisition and its ledger
        // check. It reuses only node coordinates. Every residue is regenerated.
        if (o.cancelled() || !resources::charge(remaining, missing)) return {};
        result.highest = std::max(result.highest, bits);
        if (nodes.empty()) {
            const auto before = physical;
            nodes = piecewise_residual_starts(p, held, missing, bits, o, physical);
            const auto values = physical.source_values - before.source_values;
            result.work.evaluations = resources::add(result.work.evaluations, values);
            result.work.evaluation_terms = resources::add(result.work.evaluation_terms,
                resources::multiply(values, p.coefficients.size()));
            result.work.candidate_sweeps = resources::add(result.work.candidate_sweeps,
                physical.small_sweeps - before.small_sweeps);
        } else {
            auto counted = o;
            counted.goal = CPS_ROOT_APPROXIMATION;
            if (!piecewise_residual_owners_meet_goal(held, p.coefficients.size() - 1 - missing, bits, counted) ||
                !std::all_of(nodes.begin(), nodes.end(), [](const ComplexBall &z) {
                    return acb_is_exact(z.value()) && acb_is_finite(z.value());
                })) return {};
        }
        if (nodes.size() != missing || !distinct(nodes) || o.cancelled() || !resources::charge(remaining, 1))
            return {};
        auto source = make_piecewise_residual_source(p, held, missing, bits, o, physical);
        if (!source) return {};
        EnginePolicy policy;
        policy.regeneration.value_only = true;
        cps_options bounded = o;
        bounded.max_work_bits = static_cast<uint64_t>(bits);
        const std::vector<slong> precisions(missing, bits);
        for (unsigned i = 0; i < limit; ++i) {
            if (!resources::charge(remaining, missing)) return {};
            Poles residues;
            uint64_t maximum = 0;
            CandidateStatistics measured{};
            // Regeneration already records every attempted source evaluation
            // and its full original coefficient-term count, including refusals.
            const bool regenerated = regenerate_residues(residues, *source, nodes, {}, {}, precisions,
                                                         bounded, measured, maximum, &policy, false);
            statistics::add_saturating(result.work, measured, statistics::candidate_fields);
            if (!regenerated) return {};
            std::vector<Root> regions;
            std::vector<uint8_t> inactive;
            if (secular_inclusion_cover(regions, inactive, nodes, residues, false, 1, bits, bounded) &&
                piecewise_residual_cover_meets_goal(regions, held, index, o, missing, bits) && !o.cancelled())
                return {std::move(regions), std::move(nodes), i + 1};
            if (o.cancelled() || i + 1 == limit) return {};
            nodes = nearby_proposals(nodes, residues, o, bits, remaining, result.work);
            carried = nodes;
            if (nodes.empty()) return {};
        }
        return {};
    }

    void refine_counted(ResidualStage &counted, const cps_options &o, slong bits, unsigned left) {
        if (!left || o.cancelled()) return;
        std::vector<Root> groups;
        for (const auto &root : counted.cover)
            if (root.count > root.multiplicity) groups.push_back(root);
        if (groups.empty()) return;
        auto individual = o;
        individual.goal = CPS_ROOT_ACCURACY;
        auto fine = stage(individual, bits, left, std::move(counted.poles));
        if (fine.cover.empty() || o.cancelled() || !resources::charge(remaining, 1)) return;
        std::vector<RootCountLowerBound> lower;
        for (auto &root : fine.cover) lower.push_back({std::move(root)});
        CountClosureWork closure;
        auto replacements = close_counted_components(groups, lower, bits, individual, closure);
        if (!replacements) return;
        // Keep every already-resolved box verbatim. Inside each grouped parent
        // closure requires contained, disjoint children with the parent's mass.
        std::vector<Root> proposed;
        for (const auto &root : counted.cover)
            if (root.count == root.multiplicity) proposed.push_back(root);
        for (auto &root : *replacements) proposed.push_back(std::move(root));
        if (piecewise_residual_cover_meets_goal(proposed, held, index, o, missing, bits) && !o.cancelled())
            counted.cover = std::move(proposed);
    }
};

void project_off_axis(std::vector<Root> &roots, const cps_options &o, uint64_t &visits) {
    for (auto &root : roots) {
        if (o.cancelled()) return;
        ++visits;
        mark_nonreal_from_endpoints(root);
    }
}
} // namespace

PiecewiseResidualResult finish_piecewise_residual(const DensePolynomial &p, std::vector<Root> &held,
    const RootIndex &index, const cps_options &caller, uint64_t covered, uint64_t before) {
    // The finisher is the piecewise method's own work: the caller's iteration budget, which bounds each solve of the
    // classical and secular methods, does not bound its locator's sweeps or its small secular solves (docs/api.md,
    // "Iteration budget"). Its work and every other limit are the caller's.
    const cps_options o = [&] {
        auto own = caller;
        own.max_iterations = 0;
        return own;
    }();
    PiecewiseResidualResult result;
    if (p.coefficients.empty()) return result;
    const auto degree = p.coefficients.size() - 1;
    if (!piecewise_residual_eligible(o, degree, covered) || before > o.work_units || o.cancelled()) return result;
    // The quotient P / (a * held) is a polynomial only if no root is held twice: the proof rests on the held boxes
    // being pairwise disjoint. Every piecewise publication keeps them so; checked here, once, at the cost of one
    // sweep, since a violation would make the inclusion test's identity false (independent review, 29 November 2026).
    if (!disjoint(held, 0)) return result;
    const auto missing = degree - covered;
    // At most one unit per sixteen ordinary units already spent. The smaller
    // cap also keeps this offer inside the current parent call's unused credit.
    const auto allowance = std::min(before / 16, o.work_units - before);
    ResidualTrial trial{p, held, index, missing, allowance, result};
    // The first short stage tries ordinary stragglers. The second pays for a
    // finer original enclosure and allows more nearby generations. Both share
    // the same fixed balance. A finer goal may use only the slots left over.
    // The 53-bit goal was qualified at 384 and 768 working bits (28-29 November 2026): a higher goal needs its
    // extra bits in every original value too, so the first stage rises with the goal and the second doubles it.
    // Both stay inside the caller's precision cap; where the cap merges them, one stage gets both allowances.
    const slong cap = static_cast<slong>(std::min<uint64_t>(o.max_work_bits, uint64_t(1) << 30));
    const slong first = 384 + std::max<slong>(0, static_cast<slong>(o.bits) - 53);
    std::vector<std::pair<slong, unsigned>> stages{{std::min(first, cap), 4}};
    if (std::min(2 * first, cap) > stages.front().first)
        stages.emplace_back(std::min(2 * first, cap), 16);
    else
        stages.front().second += 16;
    // The accuracy goal publishes single simple roots only: the counted cover comes first, as for any goal, and is
    // published only once the individual refinement has split every group.
    auto counted_query = o;
    if (o.goal == CPS_ROOT_ACCURACY) counted_query.goal = CPS_ROOT_APPROXIMATION;
    for (const auto &[bits, limit] : stages) {
        // A later stage starts from the earlier one's last proposals. It starts from a fresh locator only where
        // those were refused before a generation ran (their acquisition, k units, and the source, one, are all it
        // spent): a fresh start after a stage that ran its generations spent 1,452 units where the carried stage
        // alone spent 842, on a tight group of twelve that neither splits (29 November 2026).
        ResidualStage counted;
        bool fresh = trial.carried.empty();
        if (!fresh) {
            const uint64_t before = trial.remaining;
            counted = trial.stage(counted_query, bits, limit, std::exchange(trial.carried, {}));
            fresh = counted.cover.empty() && before - trial.remaining <= missing + 1;
        }
        if (fresh && !o.cancelled())
            counted = trial.stage(counted_query, bits, limit);
        if (counted.cover.empty()) continue;
        trial.refine_counted(counted, o, bits, limit - counted.generations);
        if (!piecewise_residual_cover_meets_goal(counted.cover, held, index, o, missing, bits)) {
            result.grouped = true;
            if (o.cancelled()) break;
            continue;
        }
        result.grouped = false;
        if (resources::charge(trial.remaining, 1)) {
            project_off_axis(held, o, result.metadata_visits);
            project_off_axis(counted.cover, o, result.metadata_visits);
        }
        result.cancelled_after_count = o.cancelled();
        result.additions = std::move(counted.cover);
        break;
    }
    result.units = allowance - trial.remaining;
    result.original_values = trial.physical.source_values;
    result.owner_visits = trial.physical.owner_visits;
    return result;
}
} // namespace certpolysolve::detail
