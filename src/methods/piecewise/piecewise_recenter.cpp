// A counted original-source disk accounts for every root still owed by this component.
// Smaller independently built source jets can resolve a group hidden by the parent's
// coefficient uncertainty. One parent per component, at most three source precisions.
#include "methods/piecewise/piecewise_state.hpp"
#include "methods/piecewise/piecewise_jet_source.hpp"
#include "methods/piecewise/piecewise_radius_search.hpp"
#include "certify/chart_certificate.hpp"
#include "certify/source_jet_count.hpp"
#include "core/dovetail.hpp"
#include "core/resource_limits.hpp"

namespace certpolysolve::detail {
namespace {
RealBall power_of_two(slong exponent) {
    RealBall radius;
    arb_one(radius.value());
    arb_mul_2exp_si(radius.value(), radius.value(), exponent);
    return radius;
}

RealBall distance(const acb_t point, const acb_t center, slong bits) {
    ComplexBall delta;
    RealBall result;
    acb_sub(delta.value(), point, center, bits);
    acb_abs(result.value(), delta.value(), bits);
    return result;
}

// Four equal steps in log-radius. Check any exponent used by the order-K Taylor
// constructor before its signed multiplication. Saturated or non-dyadic scales decline.
std::vector<slong> child_scales(const RootModel &parent, const ComplexBall &center,
                                const cps_options &options, slong bits, slong order) {
    RealBall goal;
    goal_half_width(goal.value(), center.value(), options, bits);
    if (!arb_is_exact(parent.radius.value()) || !arb_is_positive(parent.radius.value()) ||
        !arb_is_positive(goal.value()) || !arb_is_finite(goal.value())) return {};
    Float upper;
    arb_get_ubound_arf(upper.value(), goal.value(), bits);
    slong outer = arf_abs_bound_lt_2exp_si(arb_midref(parent.radius.value()));
    slong inner = arf_abs_bound_lt_2exp_si(upper.value());
    if (outer == WORD_MIN || inner == WORD_MIN || inner >= outer) return {};
    --outer; --inner;
    auto expected = power_of_two(outer);
    if (!arb_equal(expected.value(), parent.radius.value())) return {};
    const int128 span = int128(outer) - int128(inner);
    std::vector<slong> exponents;
    for (slong step = 1; step <= 4; ++step) {
        const auto exponent = static_cast<slong>(int128(outer) - (step * span + 3) / 4);
        slong product;
        if (multiply_overflows(exponent, order + 1, &product)) return {};
        if (exponents.empty() || exponent != exponents.back()) exponents.push_back(exponent);
    }
    return exponents;
}

// Largest dyadic child whose closed disk lies strictly inside the source-counted
// parent. A power equal to the available clearance is halved once.
std::optional<slong> largest_child_scale(const ComplexBall &center, const RootModel &parent,
                                         const RealBall &parent_radius, slong bits) {
    const auto offset = distance(center.value(), parent.center.value(), bits);
    RealBall clearance, reach;
    arb_sub(clearance.value(), parent_radius.value(), offset.value(), bits);
    if (!arb_is_positive(clearance.value()) || !arb_is_finite(clearance.value())) return {};
    Float lower;
    arb_get_lbound_arf(lower.value(), clearance.value(), bits);
    slong exponent = arf_abs_bound_lt_2exp_si(lower.value());
    if (exponent == WORD_MIN) return {};
    --exponent;
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        auto radius = power_of_two(exponent);
        arb_add(reach.value(), offset.value(), radius.value(), bits);
        if (arb_lt(reach.value(), parent_radius.value())) return exponent;
        if (exponent == WORD_MIN) return {};
        --exponent;
    }
    return {};
}

struct RecoveryBudget {
    const cps_options &options;
    cps_result &result;
    PiecewiseRootStatistics &stats;
    uint64_t retained_bytes;
    double round_start, round_allowance;
    double remaining_work() const {
        return std::max(0.0, round_allowance - (counted_work(stats.work) - round_start));
    }
    bool available(uint64_t units = 1) const {
        const auto spent = result.progress.work_units_this_call;
        return !options.cancelled() && spent <= options.work_units && units <= options.work_units - spent;
    }
    bool take(uint64_t units = 1) {
        if (!available(units)) return false;
        result.progress.work_units_this_call += units;
        result.statistics_v2.work_units = resources::add(result.statistics_v2.work_units, units);
        return true;
    }
    template<class Operation>
    auto metered(slong bits, slong terms, Operation operation) {
        CountContext meter{result.statistics_v2};
        meter.cancellation = &options;
        const double weight = operation_weight(bits);
        const double length = static_cast<double>(terms);
        const auto &prices = piecewise_work_factors;
        const double setup = (prices.count + prices.restriction) * length;
        meter.allowance = std::max(0.0, (remaining_work() / weight - setup) / prices.count);
        auto answer = operation(meter);
        // One model pass for the restriction/analytic tail and one for its
        // coefficient enclosure. The native meter prices the actual transforms.
        stats.work.restriction += length * weight;
        stats.work.count += (length + meter.metered) * weight;
        return answer;
    }
    slong disk_count(const RootModel &model, const RealBall &fraction, slong bits) {
        return metered(bits, acb_poly_length(model.polynomial.value()),
                       [&](CountContext &meter) { return count_source_jet(model, fraction, bits, &meter); }).count;
    }
};

std::optional<RootModel> rebuild(const DensePolynomial &input, const ComplexBall &center, slong exponent,
                                slong order, slong bits, RecoveryBudget &budget) {
    const uint64_t n = input.coefficients.size();
    const double weight = operation_weight(bits);
    const double length = static_cast<double>(n), columns = static_cast<double>(order + 1);
    const double column_terms = columns * (length - static_cast<double>(order) / 2);
    // Exact sum of the charged operations below. Reserve one complete jet
    // before spending the first full pass of the round on a partial model.
    const auto &prices = piecewise_work_factors;
    const double source_work = (prices.enclosures * (2 * length + 3 * column_terms - 2 * columns) +
                                prices.finisher * column_terms) * weight;
    if (source_work > budget.remaining_work()) return {};
    // Source snapshot, one divided polynomial, its evaluator derivative, powers and block sums.
    // At most five input lengths of complex balls are simultaneously live in this extra construction.
    // Six mantissas per ball include its two midpoints, rounding scratch and limb allocation.
    if (!resources::storage_fits(resources::add(budget.retained_bytes, PiecewiseJetSource::storage_bound(n, 1, bits)),
                                 budget.options.temporary_bytes))
        return {};
    // Input snapshot, four passes per column (divide, derivative, finite scan, evaluate), terminal tail pass.
    if (!budget.available(2 + 4 * uint64_t(order + 1)) || !budget.take()) return {};
    ComplexPolynomial coefficients;
    ComplexBall value;
    for (size_t j = 0; j < n; ++j) {
        if (budget.options.cancelled()) return {};
        input.coefficients[j].enclose(value.value(), bits);
        acb_poly_set_coeff_acb(coefficients.value(), static_cast<slong>(j), value.value());
        budget.stats.work.enclosures += weight;
    }
    PiecewiseJetSource source(std::move(coefficients), bits);
    return source.model_once(center.value(), exponent, order, [&](slong k) {
        if (k > order) {
            if (!budget.take()) return false;
            budget.stats.work.enclosures += static_cast<double>(n - uint64_t(k)) * weight;
            return true;
        }
        if (!budget.take(4)) return false;
        const double terms = static_cast<double>(n - uint64_t(k));
        budget.stats.work.enclosures += (3 * terms - 1) * weight;
        budget.stats.work.finisher += terms * weight;
        return true;
    });
}

// A source certificate's enclosing ball contains the exact export rectangle. The strict
// tests make a boundary contact or a partially overlapping old rectangle a refusal.
bool strictly_in(const Root &root, const ComplexBall &center, const RealBall &radius, slong bits) {
    const auto d = distance(root.box.value(), center.value(), bits);
    return arb_lt(d.value(), radius.value());
}

std::vector<Root> resolve(const RootModel &child, const RootModel &parent, const RealBall &parent_radius,
                          slong mass, slong bits, const PiecewiseRootConfig &config, RecoveryBudget &budget) {
    const slong order = acb_poly_degree(child.polynomial.value());
    RootVector points(order);
    const slong number = proposals(points, child, budget.options, budget.result.statistics_v3,
                                   bits, budget.stats, config);
    std::vector<bool> stable(static_cast<size_t>(number), false);
    polish(points, number, child, budget.options, bits, budget.stats, &stable, config);
    std::vector<Root> boxes;
    uint64_t accounted = 0;
    for (slong j = 0; j < number && !budget.options.cancelled(); ++j) {
        Root root;
        ++budget.stats.proposals;
        if (!certify_root_model(root, child, points[j], budget.options, bits, nullptr,
                                &budget.stats.certificate, nullptr, nullptr, order, false,
                                &budget.stats.work.certificate) ||
            !approximation_met(root, budget.options.bits, budget.options.absolute_tolerance, bits) ||
            !strictly_in(root, child.center, child.radius, bits) ||
            !strictly_in(root, parent.center, parent_radius, bits)) continue;
        if (std::any_of(boxes.begin(), boxes.end(),
                        [&](const Root &old) { return acb_overlaps(old.box.value(), root.box.value()); })) continue;
        accounted += root.count;
        boxes.push_back(std::move(root));
        if (accounted == static_cast<uint64_t>(mass)) return boxes;
        if (accounted > static_cast<uint64_t>(mass)) throw std::logic_error("source goals exceed counted parent");
    }
    return {};
}
} // namespace

void PiecewiseRootState::Impl::recenter_failed_jet(const RootModel &parent, const cps_options &options,
                                                  double round_work_left, uint64_t retained_bytes) {
    const slong order = acb_poly_degree(parent.polynomial.value());
    // degree excludes the exact zero roots and covered includes them: the debt is the nonzero roots still owed only
    // without zeros, which the only caller requires (review of 29 November 2026, L2).
    if (zeros) return;
    const auto debt = static_cast<uint64_t>(degree) - covered;
    RecoveryBudget budget{options, result, stats, retained_bytes, counted_work(stats.work), round_work_left};
    const auto first_bits = resources::precision_product(precision, 2);
    if (!parent.input_jet || parent.divisor_index() || !debt || order < 1 || debt > static_cast<uint64_t>(order) ||
        owner_candidate.size() > static_cast<size_t>(degree) || uint64_t(first_bits) > options.max_work_bits ||
        !resources::storage_fits(resources::add(retained_bytes, PiecewiseJetSource::storage_bound(length, 1, first_bits)),
                                 options.temporary_bytes)) return;
    // At least the parent check, one complete source build and one child count,
    // one local solve and the final publication must fit even the shortest successful run.
    if (!budget.available(6 + 4 * uint64_t(order + 1)) || !budget.take()) return;
    counted_parent_tried = true;
    ++stats.recenter_checks;
    const slong mass = static_cast<slong>(debt);
    RealBall fraction, one;
    arb_one(one.value());
    if (arb_is_positive(parent.proposal_radius.value()) && arb_le(parent.proposal_radius.value(), one.value()))
        arb_get_mid_arb(fraction.value(), parent.proposal_radius.value());
    else {
        // The inner three quarters keep the source remainder away from its boundary maximum.
        arb_set_ui(fraction.value(), 3);
        arb_mul_2exp_si(fraction.value(), fraction.value(), -2);
    }
    if (budget.disk_count(parent, fraction, precision) != mass) return;
    RealBall parent_radius;
    arb_mul(parent_radius.value(), parent.radius.value(), fraction.value(), precision);
    const auto clear = [&](const Root &root) {
        stats.work.walk += operation_weight(precision);
        auto dist = distance(root.box.value(), parent.center.value(), precision);
        return arb_gt(dist.value(), parent_radius.value());
    };
    for (const auto &root : result.roots)
        if (options.cancelled() || !clear(root)) return;
    for (size_t i = 0; i < owner_candidate.size(); ++i)
        if (options.cancelled() || (ownership->active(i) && !clear(ownership->proof(i)))) return;
    stats.recenter_located += debt;
    uint64_t evaluations = 0;
    auto local = group_derivative_centre(parent, mass, fraction, heuristics::newton_cover_steps(options.bits),
                                         precision, evaluations);
    stats.work.polish += static_cast<double>(evaluations + 1) * static_cast<double>(order + 1) * operation_weight(precision);
    if (!local) return;
    ComplexBall center;
    acb_mul_arb(center.value(), local->value(), parent.radius.value(), precision);
    acb_add(center.value(), center.value(), parent.center.value(), precision);
    acb_get_mid(center.value(), center.value());
    const auto scales = child_scales(parent, center, options, precision, order);
    if (scales.empty()) return;
    const auto maximum = largest_child_scale(center, parent, parent_radius, precision);
    slong product;
    if (!maximum || *maximum < scales.back() || multiply_overflows(*maximum, order + 1, &product)) return;
    CountedRadiusSearch radii(scales.back(), *maximum, mass);
    // Keep a source construction, one child question, the local solve and
    // publication affordable while testing the original paid parent.
    const uint64_t source_units = 2 + 4 * uint64_t(order + 1);
    if (budget.available(source_units + 4) && budget.remaining_work() > 0) {
        auto translated = budget.metered(precision, order + 1, [&](CountContext &meter) {
            return TranslatedSourceJet::make(parent, center, precision, meter);
        });
        if (translated) {
            radii.refine(*maximum, scales, [&](slong exponent) -> std::optional<slong> {
                if (!budget.available(source_units + 4) || !budget.take()) return {};
                const auto radius = power_of_two(exponent);
                return budget.metered(precision, order + 1, [&](CountContext &meter) {
                    return translated->count(radius, meter);
                }).count;
            });
        }
    }
    if (radii.excluded()) return;
    for (slong multiplier : {2L, 4L, 8L}) {
        const slong bits = resources::precision_product(precision, multiplier);
        if (static_cast<uint64_t>(bits) > options.max_work_bits || budget.remaining_work() <= 0) return;
        const slong built_at = radii.sufficient().value_or(*maximum);
        auto model = rebuild(input, center, built_at, order, bits, budget);
        if (!model) return;
        ++stats.recenter_levels;
        radii.refine(built_at, scales, [&](slong exponent) -> std::optional<slong> {
            if (!budget.available(3) || !budget.take()) return {};
            return budget.disk_count(*model, power_of_two(exponent - built_at), bits);
        });
        if (radii.excluded()) return;
        const auto smallest = radii.sufficient();
        if (!smallest) continue;
        if (!budget.take()) return;
        auto child = *smallest == built_at ? std::move(*model) :
            restricted_root_model(*model, power_of_two(*smallest - built_at), bits);
        auto goals = resolve(child, parent, parent_radius, mass, bits, config, budget);
        if (goals.empty()) continue;
        if (!budget.take()) return;
        // The complete, disjoint batch lies strictly in the original-source parent, strictly
        // clear of both live ledgers. Finish atomically; partial batches never alter ownership.
        for (auto &root : goals) {
            stats.recenter_roots += root.count;
            publish_disjoint_goal_root(std::move(root));
        }
        for (auto &held : result.roots) {
            stats.work.walk += 1;
            mark_nonreal_from_endpoints(held);
        }
        return;
    }
}
} // namespace certpolysolve::detail
