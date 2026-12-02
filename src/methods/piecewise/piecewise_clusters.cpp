// PiecewiseRootState::Impl::cluster_jets (the class: piecewise_state.hpp): a study, behind three switches of
// PiecewiseRootConfig that are off everywhere (cluster_search, cluster_places, cluster_owned).
//
// What it is for. A round finishes the roots its models can. What is left sends the whole solve to the next rung,
// where every ring that holds an unfinished root is built again at twice the model's bits for all of its charts,
// and every candidate left in the pool is tried again in every chart that holds it. Measured on coefficients of
// one size at degree 16,384 with eight roots planted 2^-20 apart (22 November 2026): the first round leaves 676
// roots without a certificate, 628 of them owned (a guard holds each alone) and made ill-conditioned by the
// cluster beside them, and 48 that no candidate owns; four more rounds finish them, 30 of the solve's 39 seconds,
// the second with 94,429 certificate attempts for 615 certificates. Here, at a round's end and before the next
// rung, the roots that are left are worked on from the input itself where that costs less than the round did, in
// three parts, each with its switch so that each can be measured alone:
// - cluster_search: the roots no candidate owns are looked for by the deflated discovery (seed_missing_roots:
//   Aberth's correction against the owned roots; it stops where a cluster is, unresolved at the round's
//   precision), whatever that search's own rule for running says, and a point of it that has not settled is kept
//   as a seed;
// - cluster_places: each seed without an owner gets a model of its own made from the input (input_jet_model: a
//   Taylor jet of the whole polynomial on a small disc, order + 1 passes over the coefficients, at the precision
//   that place needs), and that model goes through what every chart's model goes through: prepare_model with
//   fresh proposals, process_pending, process_candidate;
// - cluster_owned: each owned root without its certificate gets such a model about its candidate, of a low order,
//   with no proposals.
// Nothing about a certificate is new: the model states its error as a ring's model does, and the rectangle
// certificate, the guards, ownership and the count of covered roots are the round's own.
//
// What is a guide and what is a proof. The disc is a guide: it reaches from the candidate toward the nearest root
// already known, and no further than a few moduli over the degree. So are the order and the precision, raised
// where nothing was certified. A wrong guess costs a model and proves nothing wrong. The proof is the certificate
// on the model, whose error bound is Taylor's remainder for the input itself.
//
// What it may spend: the counted work of the round that just ended, which the next rung would at least repeat. The
// models start only where the unfinished roots at an owned root's price are within that, and stop when it is
// spent. A model's passes are block evaluations of the input (PiecewiseJetSource) and are charged as the
// finisher's evaluations are. It runs after the next round has been scheduled, so nothing it is
// refused takes part in the choice of the next rung (schedule_next_round reads the round's counters; start_round
// takes its baselines afterwards).
//
// State: none of its own; it uses the round's pending work (free at a round's end) and raises `precision` for the
// duration of one model's work, restoring it on every path.
#include "methods/piecewise/piecewise_state.hpp"
#include "core/dovetail.hpp"
#include "core/resource_limits.hpp"
#include "core/telemetry.hpp"
#include "methods/piecewise/piecewise_jet_source.hpp"
#include <cmath>
#include <complex>
#include <limits>

namespace certpolysolve::detail {
namespace {
// Study values, each with what it stands for; none has been tuned.
// An owned root's model: the root is alone in its disc and its candidate is near the centre, where the remainder
// of any order is small (|w|^(order + 1) of the bound); the certificate's own jet at the candidate is cubic.
constexpr slong cluster_order_owned = 4;
// A place the search found may hold a cluster. Measured in the lab on eight roots 2^-20 apart at degree 16,384, on
// a disc that reaches to the nearest root of the ring (2^-12): order 16 certifies all eight (0.08 s), order 32 too
// (0.15 s). Where a certificate is refused for the model's remainder the order grows by the step, to the cap.
constexpr slong cluster_order_place = 16, cluster_order_step = 8, cluster_order_max = 48;
// What the search for the roots no candidate owns may spend, as a share of the round's counted work (its own
// parameter: seed_missing_roots). A quarter: it is one of three parts of this work.
constexpr double cluster_search_share = 0.25;
// A disc's radius is at most this many moduli over the degree. The remainder of order K on the disc of radius r
// about c is at most (n r / |c|)^(K+1) / (K+1)! of the sum of the terms' sizes (the binomials C(j, K+1) against
// n^(K+1) / (K+1)!); with n r / |c| = 4 that is 2^-14 at order 16 and 2^-56 at order 32, before the factor
// |w|^(K+1) that a root near the centre adds.
constexpr double cluster_reach = 4;
// Raises of the order and of the precision for one target, together.
constexpr int cluster_retries = 2;

struct ScopedPrecision {
    slong &target;
    const slong saved;
    ScopedPrecision(slong &t, slong value) : target(t), saved(t) { target = value; }
    ~ScopedPrecision() { target = saved; }
};
} // namespace

void PiecewiseRootState::Impl::cluster_jets(const cps_options &o, size_t first_seed, bool searched) {
    if (!(config.cluster_search || config.cluster_places || config.cluster_owned) || config.axis_only || supplied ||
        !ownership || !config.source_finisher || !length || pending || finished() || o.cancelled() ||
        result.roots.empty())
        return;
    const uint64_t unfinished = static_cast<uint64_t>(length - 1) - covered;
    if (!unfinished) return;
    // The round's counted work, and what the unfinished roots would cost at an owned root's price.
    const double budget = counted_work(stats.work) - round_start_work;
    const double terms = static_cast<double>(degree + 1);
    const slong round_precision = std::max<slong>(128, static_cast<slong>(stats.arithmetic_bits));
    // A model's passes are the finisher's kind of work and are charged as such: block evaluations of the input at
    // the working precision, one a Taylor coefficient (PiecewiseJetSource).
    const auto model_work = [&](slong order, slong bits) {
        return piecewise_work_factors.finisher * static_cast<double>(order + 1) * terms * operation_weight(bits);
    };
    if (static_cast<double>(unfinished) * model_work(cluster_order_owned, round_precision) > budget) return;
    StageTimer timer(stats.cluster_jet_ns);
    ++stats.cluster_calls;
    struct Unfinished { // a call after which a round still runs added its work to that round
        Impl &state;
        ~Unfinished() { if (!state.finished()) ++state.stats.cluster_calls_unfinished; }
    } unfinished_call{*this};
    const double work_at_start = counted_work(stats.work);
    const auto spent = [&] { return counted_work(stats.work) - work_at_start; };
    using Complex = std::complex<double>;
    const auto approximate = [](const acb_t z) {
        return Complex(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    };
    // 1. The roots no candidate owns: where are they? Where this round's end has not searched by the search's own
    // rule, the search is run here. The seeds added to the pool since `first_seed` are this call's places, with
    // those of earlier searches that are still without an owner.
    std::vector<std::pair<size_t, bool>> targets; // a candidate of the pool, and whether it owns a root
    first_seed = std::min(first_seed, carried.size());
    const size_t seeds_before = carried.size();
    if (config.cluster_search && !searched && ownership->count() < static_cast<uint64_t>(degree))
        seed_missing_roots(o, cluster_search_share, true);
    stats.cluster_seeds += carried.size() - seeds_before;
    if (config.cluster_places) {
        for (const size_t k : limited_seeds)
            if (k < first_seed && !dropped(k) && owner_of(k) == PiecewiseOwnership::none && !guards.contains(carried[k].value()))
                targets.emplace_back(k, false);
        for (size_t k = first_seed; k < carried.size(); ++k) targets.emplace_back(k, false);
    }
    // 2. The owned roots without their certificate.
    if (config.cluster_owned)
        for (const size_t id : unfinished_owners)
            if (ownership->active(id) && id < owner_candidate.size() && owner_candidate[id] < carried.size())
                targets.emplace_back(owner_candidate[id], true);
    if (targets.empty()) return;
    // Where a root is known to be: the finished roots and the owned regions (a finished root is both).
    std::vector<Complex> known;
    known.reserve(result.roots.size() + owner_candidate.size());
    for (const auto &root : result.roots) known.push_back(approximate(root.box.value()));
    for (size_t id = 0; id < owner_candidate.size(); ++id)
        if (ownership->active(id)) known.push_back(approximate(ownership->proof(id).box.value()));
    // The input at a model's precision, with the polynomials its Taylor coefficients are evaluated from; made
    // again where the precision changes. An enclosure and each such polynomial is charged a pass of enclosures.
    std::unique_ptr<PiecewiseJetSource> source;
    const auto source_at = [&](slong bits, slong order) -> PiecewiseJetSource & {
        if (!source || source->precision() != bits) {
            ComplexPolynomial enclosed;
            ComplexBall coefficient;
            for (slong j = 0; j <= degree; ++j) {
                input.coefficients[zeros + static_cast<size_t>(j)].enclose(coefficient.value(), bits);
                acb_poly_set_coeff_acb(enclosed.value(), j, coefficient.value());
            }
            stats.work.enclosures += terms * operation_weight(bits);
            source = std::make_unique<PiecewiseJetSource>(std::move(enclosed), bits);
        }
        stats.work.enclosures += static_cast<double>(source->prepare(order)) * terms * operation_weight(bits);
        return *source;
    };
    for (const auto &[candidate, owned] : targets) {
        if (o.cancelled() || finished() || spent() > budget) break;
        if (dropped(candidate) || guards.contains(carried[candidate].value())) continue; // finished meanwhile
        // The disc: from the candidate toward the nearest root known elsewhere, and no larger than cluster_reach
        // moduli over the degree (on such a disc the remainder of order K is at most reach^(K+1) / (K+1)! of the
        // terms' sizes, whatever the roots do).
        const Complex z = approximate(carried[candidate].value());
        const size_t owner = owned ? owner_of(candidate) : PiecewiseOwnership::none;
        if (owned && owner == PiecewiseOwnership::none) continue;
        Complex own = z;
        if (owner != PiecewiseOwnership::none) own = approximate(ownership->proof(owner).box.value());
        double nearest = std::numeric_limits<double>::infinity();
        for (const auto &root : known) {
            if (owner != PiecewiseOwnership::none && root == own) continue;
            nearest = std::min(nearest, std::abs(root - z));
        }
        if (!(nearest > 0) || !std::isfinite(nearest) || !(std::abs(z) > 0)) continue;
        const double reach = cluster_reach * std::abs(z) / static_cast<double>(degree);
        double radius = std::min(nearest, reach);
        if (owner != PiecewiseOwnership::none) {
            // An owned root lies in its guard with its candidate: half the way to the next root, but no less than
            // six times the guard's half-width, so that the disc, whose radius is then rounded down to a power of
            // two, holds the root wherever in the guard it is (the candidate and the root are at most a diagonal,
            // 2.83 half-widths, apart).
            Magnitude width;
            const auto &guard = ownership->proof(owner).box;
            mag_max(width.value(), arb_radref(acb_realref(guard.value())), arb_radref(acb_imagref(guard.value())));
            const double half_width = mag_is_finite(width.value()) ? mag_get_d(width.value()) : 0;
            radius = std::min(reach, std::max(radius / 2, 6 * half_width));
        }
        if (!(radius > 0)) continue;
        const slong radius_log2 = static_cast<slong>(std::floor(std::log2(radius)));
        ComplexBall centre;
        acb_get_mid(centre.value(), carried[candidate].value());
        slong order = std::min<slong>(owned ? cluster_order_owned : cluster_order_place, degree);
        // A place's model stands in for the next round's work at that place, so it starts at the next round's
        // precision (schedule_next_round has set `precision` before this call); an owned root's at the round's. Since
        // the first rung's precision rule (b9a8887b) the round that ended can be a word shorter than the ladder's,
        // and a seed stopped at the round's resolution is where that precision was not enough (the test's four
        // roots 2^-24 apart: no root at 128 bits in twelve models, all four from one model at the next rung's 181).
        slong bits = owned ? round_precision : std::max(round_precision, precision);
        for (int attempt = 0; attempt <= cluster_retries && !o.cancelled(); ++attempt) {
            if (spent() + model_work(order, bits) > budget || static_cast<uint64_t>(bits) > o.max_work_bits) break;
            const auto made = source_at(bits, order).model(centre.value(), radius_log2, order);
            ++(owned ? stats.cluster_owned_jets : stats.cluster_jets);
            stats.work.finisher += static_cast<double>(order + 1) * terms * operation_weight(bits);
            if (!made) break;
            const RootModel &model = *made;
            // The model's own work, as a chart's, at the model's precision: the candidate polished and certified;
            // at a place, every root of the model's polynomial in the disc proposed too.
            const uint64_t covered_before = covered, model_before = stats.model_limited, rounding_before = stats.rounding_limited;
            const uint64_t polish_before = stats.polish_rounding_stops;
            {
                ScopedPrecision raised(precision, bits);
                const std::vector<size_t> chosen{candidate};
                prepare_model(model, o, !owned, &chosen);
                const bool inspect = config.counted_parent_recenter && !owned && !counted_parent_tried &&
                    !zeros && model_bits > piecewise_initial_model_bits && o.goal == CPS_ROOT_APPROXIMATION &&
                    o.bits == 53 && o.absolute_tolerance.zero() && !o.real_only && !o.region.set();
                const slong ordinary = pending ? pending_count : 0;
                uint64_t interior_failures = 0;
                while (pending && !o.cancelled()) process_pending(model, o, inspect ? &interior_failures : nullptr);
                pending.reset();
                if (inspect && ordinary > 0 && interior_failures == static_cast<uint64_t>(ordinary) &&
                    covered == covered_before && ownership->count() == covered && !o.cancelled())
                    recenter_failed_jet(model, o, budget - spent(), source->retained_storage_bound());
            }
            (owned ? stats.cluster_owned_roots : stats.cluster_jet_roots) += covered - covered_before;
            if (counted_parent_tried && result.progress.work_units_this_call >= o.work_units) return;
            if (covered > covered_before || finished()) break;
            // Nothing certified. More bits where the arithmetic was short: a refusal for rounding says so, and so
            // does a polish that stopped because a Newton step had no bits left with no certificate after it (a
            // candidate that is at its root stops so too, and is certified). Else a longer jet about the point the
            // polish has reached (the candidate's place in the pool, which process_candidate moved there): the
            // remainder at a root goes with the root's distance from the jet's centre.
            const uint64_t rounding = stats.rounding_limited - rounding_before, remainder = stats.model_limited - model_before;
            const bool short_of_bits = rounding > remainder || (!remainder && stats.polish_rounding_stops > polish_before);
            if (short_of_bits)
                bits = resources::precision_product(bits, 2);
            else if (order < std::min<slong>(cluster_order_max, degree))
                order = std::min<slong>(std::min<slong>(cluster_order_max, degree), order + cluster_order_step);
            else
                break;
            acb_get_mid(centre.value(), carried[candidate].value());
        }
    }
}
} // namespace certpolysolve::detail
