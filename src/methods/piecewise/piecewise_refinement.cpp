// Whether a second ordinary round should serve both unresolved discovery and final accuracy
// at a stronger rung. These prices schedule work and can never publish a root.
#include "methods/piecewise/piecewise_state.hpp"
#include "core/dovetail.hpp"
#include <bit>

namespace certpolysolve::detail {
namespace {
constexpr slong intermediate_model = 2 * piecewise_initial_model_bits;
constexpr slong strong_model = 2 * intermediate_model;

// Holding the source enclosure for the hull, or the hull together with the dry walk's
// heights, vertex indices and two slope arrays. Allow double capacity for growing vectors.
uint64_t price_storage(uint64_t length, slong precision, size_t ledger_capacity) {
    const uint64_t limbs = static_cast<uint64_t>(resources::whole_limbs(precision)) / FLINT_BITS;
    const uint64_t ball = sizeof(acb_struct) + 4 * limbs * sizeof(ulong);
    constexpr uint64_t hull = 4 * sizeof(slong);
    constexpr uint64_t walk = 2 * sizeof(slong) + 3 * sizeof(double);
    return resources::add(ledger_capacity, resources::multiply(length, hull + std::max(2 * ball, walk)));
}

uint64_t rung_cost(const CoefficientEnvelope &envelope, slong model_bits, const cps_options &o,
                   PiecewiseRingPolicy policy, PiecewiseWork &work) {
    const uint64_t length = static_cast<uint64_t>(envelope.degree()) + 1;
    const uint64_t levels = 1 + static_cast<uint64_t>(std::bit_width(length - 1));
    // The constructor's maximum local Taylor length. One source-length, logarithmic-depth
    // traversal with at most a quadratic local solve per visit bounds this *dry* comparison.
    const auto terms = 4 * (static_cast<uint64_t>(model_bits) + 16) + 1;
    const auto limit = resources::multiply(resources::multiply(length, levels), resources::multiply(terms, terms));
    if (limit == resources::unlimited) return resources::unlimited;
    work.scheduling += static_cast<double>(length) * static_cast<double>(levels);
    const auto estimate = estimate_piecewise_rung(envelope, model_bits, [&](uint64_t cost) {
        ++work.scheduling;
        return cost > limit || o.cancelled();
    }, policy);
    const auto total = resources::add(estimate.construction_work, estimate.local_work);
    if (o.cancelled() || !estimate.available || estimate.truncated || total > limit) return resources::unlimited;
    const auto bits = static_cast<uint64_t>(piecewise_rung_precision(o.bits, model_bits));
    return resources::multiply(resources::add(total, length), bits);
}
} // namespace

bool partial_refinement_fits(uint64_t unfinished, uint64_t hard, uint64_t intermediate,
                             uint64_t strong, uint64_t discovery_reserve) {
    if (!hard || hard > unfinished || intermediate == resources::unlimited ||
        strong == resources::unlimited || discovery_reserve == resources::unlimited) return false;
    const uint128 budget = uint128{unfinished} * intermediate;
    const uint128 opportunity = uint128{unfinished - hard} * strong;
    return opportunity <= budget && uint128{unfinished} * discovery_reserve <= budget - opportunity;
}

bool PiecewiseRootState::Impl::supports_partial_refinement(const cps_options &o) const {
    return config.price_partial_refinement && config.predicted_refinement && config.source_finisher &&
           !supplied && !config.axis_only && o.goal == CPS_ROOT_APPROXIMATION && o.bits == CPS_DEFAULT_BITS &&
           o.absolute_tolerance.zero() && o.max_work_bits >= static_cast<uint64_t>(piecewise_rung_precision(o.bits, strong_model));
}

void PiecewiseRootState::Impl::note_shortfall(size_t id, bool passed, ChartFailure failure, uint64_t bits) {
    if ((!passed && failure == ChartFailure::Domain) || owner_finished(id)) return;
    ++stats.work.scheduling;
    // Owner IDs are stable, including when superseded. A sparse old ID outside the cap earns no credit.
    const uint64_t maximum = std::min<uint64_t>({resources::multiply(static_cast<uint64_t>(degree) + 1, 2),
                                                  config.model_storage_bytes, settings.temporary_bytes, SIZE_MAX});
    if (id >= maximum) return;
    if (id >= owner_shortfalls.size()) {
        const auto old = owner_shortfalls.size();
        if (id >= owner_shortfalls.capacity()) {
            const auto next = std::min(maximum, std::max<uint64_t>(id + 1, resources::multiply(owner_shortfalls.capacity(), 2)));
            owner_shortfalls.reserve(static_cast<size_t>(next));
            stats.work.scheduling += static_cast<double>(old);
        }
        owner_shortfalls.resize(id + 1);
        stats.work.scheduling += static_cast<double>(id + 1 - old);
    }
    auto &evidence = owner_shortfalls[id];
    if (!passed && failure == ChartFailure::ModelRemainder && bits > static_cast<uint64_t>(piecewise_initial_model_bits)) {
        if (evidence == Shortfall::Unseen) evidence = Shortfall::Hard;
    } else {
        // Every applicable observation must remain hard for this one owner to earn credit.
        evidence = Shortfall::PossiblyIntermediate;
    }
}

void PiecewiseRootState::Impl::begin_rung_price(slong refused_bits, const cps_options &o) {
    if (stats.rounds != 1 || refused_bits != piecewise_initial_model_bits || owner_shortfalls.empty() ||
        !supports_partial_refinement(o) || !ownership || !ownership->singletons()) return;
    const uint64_t n = static_cast<uint64_t>(degree), owned = ownership->count();
    if (owned >= n || n - owned > static_cast<uint64_t>(std::bit_width(n))) return;
    const auto space = std::min<uint64_t>(o.temporary_bytes, config.model_storage_bytes);
    if (!resources::storage_fits(price_storage(n + 1, precision, owner_shortfalls.capacity()), space)) return;
    auto &price = rung_price.emplace();
    price.source_precision = precision;
    price.missing = n - owned;
    price.unfinished = n + zeros - covered;
}

void PiecewiseRootState::Impl::advance_rung_price(const cps_options &o) {
    auto &price = *rung_price;
    const uint64_t n = static_cast<uint64_t>(degree);
    const auto space = std::min<uint64_t>(o.temporary_bytes, config.model_storage_bytes);
    bool skip = false;
    if (supports_partial_refinement(o) && resources::storage_fits(price_storage(n + 1, price.source_precision,
                                                                                owner_shortfalls.capacity()), space)) {
        switch (price.phase) {
        case RungPrice::Phase::Owners:
            if (unfinished_owners.size() <= n + 1) {
                uint64_t hard = 0;
                for (const size_t id : unfinished_owners) {
                    if (o.cancelled()) return;
                    ++stats.work.walk;
                    if (id < owner_shortfalls.size() && owner_shortfalls[id] == Shortfall::Hard &&
                        ownership->active(id) && !owner_finished(id) && ownership->proof(id).count == 1) ++hard;
                }
                price.hard = hard;
                if (price.hard && price.hard <= price.unfinished) {
                    decltype(owner_shortfalls){}.swap(owner_shortfalls);
                    price.phase = RungPrice::Phase::Envelope;
                    return;
                }
            }
            break;
        case RungPrice::Phase::Envelope: {
            ComplexPolynomial source;
            ComplexBall coefficient;
            for (slong j = 0; j <= degree; ++j) {
                if (o.cancelled()) return; // The same phase can restart on a later call.
                input.coefficients[zeros + static_cast<size_t>(j)].enclose(coefficient.value(), price.source_precision);
                acb_poly_set_coeff_acb(source.value(), j, coefficient.value());
                stats.work.enclosures += operation_weight(price.source_precision);
            }
            if (acb_poly_degree(source.value()) == degree && !acb_contains_zero(source.value()->coeffs) &&
                !acb_contains_zero(source.value()->coeffs + degree)) {
                price.envelope.emplace(source.value());
                stats.work.scheduling += static_cast<double>(n + 1);
                price.phase = RungPrice::Phase::Intermediate;
                return;
            }
            break;
        }
        case RungPrice::Phase::Intermediate:
            price.intermediate_cost = rung_cost(*price.envelope, intermediate_model, o, config.ring_policy, stats.work);
            if (o.cancelled()) return;
            if (price.intermediate_cost != resources::unlimited) {
                price.phase = RungPrice::Phase::Strong;
                return;
            }
            break;
        case RungPrice::Phase::Strong: {
            const auto cost = rung_cost(*price.envelope, strong_model, o, config.ring_policy, stats.work);
            if (o.cancelled()) return;
            const auto bits = static_cast<uint64_t>(piecewise_rung_precision(o.bits, strong_model));
            const auto reserve = resources::multiply(price.missing, resources::multiply(n + 1, bits));
            // U-H may gain from the intermediate. Reserve a full high-precision source pass per missing root.
            skip = partial_refinement_fits(price.unfinished, price.hard, price.intermediate_cost, cost, reserve);
            break;
        }
        }
    }
    const auto first_seed = price.first_seed;
    const bool searched = price.searched;
    rung_price.reset();
    if (!owner_shortfalls.empty()) decltype(owner_shortfalls){}.swap(owner_shortfalls);
    if (skip) {
        model_bits = strong_model;
        precision = clamped_rung(std::max(precision, piecewise_rung_precision(o.bits, model_bits)), o);
        ++stats.predicted_rungs_skipped;
    }
    cluster_jets(o, first_seed, searched);
}
} // namespace certpolysolve::detail
