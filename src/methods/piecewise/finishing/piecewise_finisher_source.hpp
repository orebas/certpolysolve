#pragma once
// Owns one exact coefficient source and its precision-keyed evaluator cache.
// The full-input finisher and zero-deflated discovery use separate instances.
// Statistics are borrowed from the stable outer state. Calls are exclusive;
// no backend view, caller point or options reference is retained.
#include "certify/attempts/compensated_certificate.hpp"
#include "certify/chart_certificate.hpp"
#include "core/heuristics.hpp"
#include "numeric/arithmetic/arf_binary64.hpp"
#include "numeric/arithmetic/machine_arithmetic.hpp"
#include "numeric/evaluate/disk_blocked_polynomial_evaluator.hpp"
#include "numeric/evaluate/polynomial_remainder.hpp"
#include "core/dovetail.hpp"
#include "numeric/arithmetic/modulus_bound.hpp"
#include "methods/piecewise/finishing/piecewise_finisher_windows.hpp"
#include "methods/piecewise/piecewise_jet_source.hpp"
#include "methods/piecewise/piecewise_statistics.hpp"
#include "methods/piecewise/piecewise_source_certificate.hpp"
#include "core/query.hpp"
#include "core/resource_limits.hpp"
#include "core/telemetry.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <list>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace certpolysolve::detail {
class PiecewiseFinisherSource final {
    // Newton ratios and the certificate are homogeneous. Keep the original
    // coefficients for both evaluation and the remainder; this object has
    // no monic-source interface or unused normalization callback.
    const std::vector<Coefficient> coefficients;
    PiecewiseRootStatistics &statistics;
    // A precision label, remainder bound and evaluator are one cache. Build a
    // replacement completely before committing it, so an exception cannot
    // leave an old label paired with values from different precisions.
    struct Cache {
        const slong precision;
        PolynomialLinearRemainder remainder;
        SharedDiskBlockedPolynomialEvaluator blocked;
        // jet_order above one: the polynomials a longer certificate's Taylor coefficients are evaluated from, made
        // at the first certificate that the linear one could not give.
        std::unique_ptr<PiecewiseJetSource> jets;
        Cache(PolynomialSnapshot snapshot, slong bits)
            : precision(bits), remainder(snapshot.coefficients()), blocked(std::move(snapshot), bits) {}
    };
    std::unique_ptr<Cache> cache;
    // A study's switch (PiecewiseRootConfig::finisher_jet_order; one everywhere: the certificate as it was). Above
    // one, a root that the linear certificate refuses is tried on a model of this order on the same disc.
    const slong jet_order;
    // A study's switch (PiecewiseRootConfig::finisher_smaller_rectangle; off everywhere: the certificate as it was).
    // On, a root that the linear certificate refuses for its remainder is tried on the same value and derivative
    // with a smaller rectangle (certify_smaller).
    const bool smaller_rectangle;
    // The compensated tier's coefficients (certify_binary64), prepared at its first call from an enclosure at the
    // two-word precision and a binary64 precision beyond it, as the certificate attempt prepares them
    // (newton_cover.cpp): the enclosure's own radius then lies below the words' residual. Empty where the tier is
    // unavailable for these coefficients.
    std::optional<CompensatedCertificate> compensated;
    bool compensated_prepared = false;
    // The tier on windows of terms, where the tier on the whole polynomial is unavailable and the caller asked for
    // them (piecewise_finisher_windows.hpp): made at its first use, empty where no envelope can be made.
    const bool use_windows;
    std::optional<FinisherWindows> windows;
    bool windows_prepared = false;
    std::optional<std::array<int64_t, 3>> previous_ball_window;
    // prepare_cache's charge a coefficient (the constructor).
    const double preparation_operations;
    // The tier's preparation in the ledger's finisher_preparation unit, a complex operation at the preparation's
    // precision (prepare_cache's own charge: the constructor): 160 to 230 ns a coefficient for degrees 256 to
    // 65,536 with random real coefficients (20 November 2026), which at 159 bits (weight 212) and the unit's 12.6 ns
    // is 0.06 to 0.09 of an operation.
    static constexpr double compensated_preparation_operations = 0.07;
    // A pass over the coefficients that the tier makes for one point alone (a retry's, or a first try's whose point
    // was not looked ahead at), in passes made in a group: 18 to 21 ns a coefficient against 3.6 to 4.0, the
    // kernel's one point against its four together (the same measurement; piecewise_work.hpp prices the group's).
    static constexpr double alone_passes = 5;
    PolynomialSnapshot original_snapshot(slong bits) const {
        ComplexPolynomial polynomial;
        ComplexBall coefficient;
        for (size_t i = 0; i < coefficients.size(); ++i) {
            coefficients[i].enclose(coefficient.value(),bits);
            acb_poly_set_coeff_acb(polynomial.value(),static_cast<slong>(i),coefficient.value());
        }
        return PolynomialSnapshot(std::move(polynomial));
    }
    Cache &prepare_cache(slong bits) {
        if (!cache || cache->precision != bits) {
            StageTimer preparation(statistics.finisher_preparation_ns);
            statistics.work.finisher_preparation +=
                preparation_operations * static_cast<double>(coefficients.size()) * operation_weight(bits);
            auto replacement = std::make_unique<Cache>(original_snapshot(bits), bits);
            cache = std::move(replacement);
        }
        return *cache;
    }
  public:
    // What prepare_cache charges a coefficient, in the ledger's finisher_preparation unit (a complex operation at
    // the cache's precision).
    // - Established: 3, kept as it was when the coefficient copy it once counted was removed.
    // - Measured (PiecewiseRootConfig::finisher_preparation_measured): 0.12. On the 551 inputs of the corpus's
    //   forced-piecewise list and the hard panel that prepare a cache, degrees 4 to 24,576, the preparation's time
    //   was 0.044 of what 3 operations charge (median; quartiles 0.032 and 0.066; by degree band 0.030 to 0.051),
    //   which is 0.09 to 0.15 of an operation, timed beside other work (20 November 2026).
    static constexpr double established_preparation_operations = 3;
    static constexpr double measured_preparation_operations = 0.12;
    PiecewiseFinisherSource(std::vector<Coefficient> owned_coefficients, PiecewiseRootStatistics &s,
                            bool windows_of_terms = false,
                            double preparation_operations_a_coefficient = established_preparation_operations,
                            slong certificate_order = 1, bool certificate_smaller_rectangle = false)
        : coefficients(std::move(owned_coefficients)), statistics(s), jet_order(certificate_order),
          smaller_rectangle(certificate_smaller_rectangle),
          use_windows(windows_of_terms), preparation_operations(preparation_operations_a_coefficient) {}
    PiecewiseFinisherSource(const PiecewiseFinisherSource &) = delete;
    PiecewiseFinisherSource &operator=(const PiecewiseFinisherSource &) = delete;
    PiecewiseFinisherSource(PiecewiseFinisherSource &&) = delete;
    PiecewiseFinisherSource &operator=(PiecewiseFinisherSource &&) = delete;
    bool evaluate(acb_t value, acb_t derivative, const acb_t point, slong bits) {
        ++statistics.finisher_evaluations;
        statistics.finisher_terms += coefficients.size();
        statistics.work.finisher += 2 * static_cast<double>(coefficients.size()) * operation_weight(bits);
        auto &prepared = prepare_cache(bits);
        ++statistics.finisher_block_evaluations;
        return prepared.blocked.evaluate(value,derivative,point);
    }
  private:
    // The tier's coefficients at its first use; false where it is unavailable for them: it holds them all at one
    // scale, the largest's, and a leading coefficient that is 0 in binary64 at that scale leaves it nothing to
    // prove with (so for coefficients spread over more than binary64's range, as 1/sqrt(k!) is, there is no
    // tier). A preparation like prepare_cache's, timed and charged with it: one enclosure a coefficient at the
    // tier's precision and the tier's own pass over them (compensated_preparation_operations).
    bool prepare_compensated() {
        if (!compensated_prepared) {
            compensated_prepared = true;
            StageTimer preparation(statistics.finisher_preparation_ns);
            const slong bits = machine::double_double_bits + machine::binary64_bits;
            statistics.work.finisher_preparation +=
                compensated_preparation_operations * static_cast<double>(coefficients.size()) * operation_weight(bits);
            const auto enclosed = original_snapshot(bits);
            compensated.emplace(enclosed.value());
            if (!compensated->available()) compensated.reset();
        }
        return compensated.has_value();
    }
    // The windows at their first use; false where there are none (not asked for, or no envelope). Their
    // preparation is an enclosure of every coefficient at 64 bits and the envelope's hull: charged as the tier's
    // own enclosures are, at that precision.
    bool prepare_windows() {
        if (!windows_prepared) {
            windows_prepared = true;
            if (use_windows) {
                StageTimer preparation(statistics.finisher_preparation_ns);
                statistics.work.finisher_preparation +=
                    compensated_preparation_operations * static_cast<double>(coefficients.size()) * operation_weight(64);
                windows.emplace(coefficients, statistics);
                if (!windows->available()) windows.reset();
            }
        }
        return windows.has_value();
    }
    // The tier's tries at one point, as CompensatedCertificate::certify makes them, counted and charged: `terms`
    // coefficients a pass, the first try's pass not charged where `ahead` stands for it (it was charged where it
    // was made), every other one a pass made alone.
    bool tries_binary64(const CompensatedCertificate &tier, Root &root, const acb_t point, const cps_options &options,
                        slong bits, const CompensatedAhead *ahead, double terms) {
        ++statistics.finisher_binary64_asked;
        const bool looked =
            ahead && ahead->made_for(arf_to_binary64(arb_midref(acb_realref(point)), ARF_RND_NEAR),
                                     arf_to_binary64(arb_midref(acb_imagref(point)), ARF_RND_NEAR), bits);
        CompensatedRetry retry;
        uint64_t tries = 1;
        bool proved = tier.certify_first(root, point, options, bits, nullptr, ahead, retry);
        for (unsigned k = 0; !proved && k < heuristics::compensated_newton_retries && retry.available; ++k) {
            const CompensatedRetry from = retry;
            ++tries;
            proved = tier.certify_again(root, from, options, bits, nullptr, retry);
        }
        statistics.finisher_binary64_tries += tries;
        statistics.work.finisher_machine += alone_passes * static_cast<double>(tries - (looked ? 1 : 0)) * terms;
        return proved;
    }
    // look_ahead_binary64 for the points asked[..] of one tier, at the binary64 points (x_re, x_im): the entries
    // made, each charged a pass over `terms` coefficients and marked with `maker` (a window's cell; nothing for the
    // tier on the whole polynomial, which is the only one its source has).
    void look_ahead_group(const CompensatedCertificate &tier, const std::vector<size_t> &asked,
                          const std::vector<double> &x_re, const std::vector<double> &x_im, const cps_options &options,
                          slong bits, double terms, std::vector<CompensatedAhead> &ahead,
                          std::array<int64_t, 3> maker = {}) {
        if (asked.empty()) return;
        ++statistics.finisher_binary64_groups;
        std::vector<CompensatedAhead> made(asked.size());
        tier.evaluate_ahead_at(x_re, x_im, options, bits, made);
        uint64_t passes = 0;
        for (size_t j = 0; j < asked.size(); ++j) {
            passes += made[j].state != CompensatedAhead::State::None;
            made[j].maker = maker;
            ahead[asked[j]] = made[j];
        }
        statistics.finisher_binary64_ahead += passes;
        statistics.work.finisher_machine += static_cast<double>(passes) * terms;
    }
  public:
    // What certify_binary64's first try computes first at each of `points`, made for all of them together
    // (CompensatedCertificate::evaluate_ahead_at: the evaluations four points at a time where the CPU has the
    // instructions, each the value one point at a time gives), into `ahead`, one entry a point. An entry stays
    // empty (State::None) where the tier is unavailable, the goal beyond it, or the point not finite or zero;
    // certify_binary64 then decides alone. Every entry made is charged here, one pass over the coefficients (over
    // the window's, with windows: the points of one cell are made together), and the try that uses it is charged
    // nothing for it. With windows an entry is marked with its cell, and certify_binary64 takes it only for a point
    // of that cell.
    void look_ahead_binary64(std::span<const acb_srcptr> points, const cps_options &options, slong bits,
                             std::vector<CompensatedAhead> &ahead) {
        ahead.assign(points.size(), CompensatedAhead{});
        if (options.cancelled() || options.bits >= static_cast<uint64_t>(machine::double_double_bits)) return;
        std::vector<double> x_re, x_im;
        std::vector<size_t> asked;
        const auto add = [&](size_t k, const acb_t at) {
            x_re.push_back(arf_to_binary64(arb_midref(acb_realref(at)), ARF_RND_NEAR));
            x_im.push_back(arf_to_binary64(arb_midref(acb_imagref(at)), ARF_RND_NEAR));
            asked.push_back(k);
        };
        if (prepare_compensated()) {
            StageTimer timer(statistics.finisher_binary64_ns);
            for (size_t k = 0; k < points.size(); ++k)
                if (acb_is_finite(points[k]) && !acb_is_zero(points[k])) add(k, points[k]);
            look_ahead_group(*compensated, asked, x_re, x_im, options, bits, static_cast<double>(coefficients.size()),
                             ahead);
            return;
        }
        if (!options.absolute_tolerance.zero() || !prepare_windows()) return;
        StageTimer timer(statistics.finisher_binary64_ns);
        // Each cell's points together, though they come apart: on a ring a cohort's owners alternate between a piece
        // of the cells' scale and its neighbours, and runs of one cell held two points on average (four rings of
        // degree 65,532, callgrind, 29 November 2026), which left the kernel's four points at a time mostly
        // unused. Every point's cell is asked for once, in the points' order, so the cells prepared, and what is
        // charged, are those of the points taken one by one.
        //
        // A group's cell must be valid until the group is evaluated. The groups waiting are those of the cells asked
        // for last, at most kept_cells - 1 of them: a point of another cell adds a group, and where that makes
        // kept_cells groups, the one asked for longest ago is evaluated, its cell still kept (fewer than kept_cells
        // others have been asked for since: FinisherWindows::kept_cells). A point without a cell may still have
        // asked for one (a cell without a tier), so it ends every group first.
        struct Group {
            FinisherWindows::Cell *cell;
            std::vector<double> x_re, x_im;
            std::vector<size_t> asked;
        };
        std::list<Group> waiting; // the cell asked for last first
        const auto evaluate = [&](const Group &group) {
            look_ahead_group(*group.cell->tier, group.asked, group.x_re, group.x_im, options, bits,
                             static_cast<double>(group.cell->terms()), ahead, group.cell->identity());
        };
        const auto evaluate_all = [&] {
            for (const Group &group : waiting) evaluate(group);
            waiting.clear();
        };
        for (size_t k = 0; k < points.size(); ++k) {
            const auto place = windows->place(points[k], bits);
            if (!place.cell) {
                evaluate_all();
                continue;
            }
            const auto group = std::find_if(waiting.begin(), waiting.end(),
                                            [&](const Group &g) { return g.cell == place.cell; });
            if (group != waiting.end()) {
                waiting.splice(waiting.begin(), waiting, group);
            } else {
                waiting.push_front({place.cell, {}, {}, {}});
                if (waiting.size() == FinisherWindows::kept_cells) {
                    evaluate(waiting.back());
                    waiting.pop_back();
                }
            }
            Group &mine = waiting.front();
            mine.x_re.push_back(arf_to_binary64(arb_midref(acb_realref(place.w.value())), ARF_RND_NEAR));
            mine.x_im.push_back(arf_to_binary64(arb_midref(acb_imagref(place.w.value())), ARF_RND_NEAR));
            mine.asked.push_back(k);
        }
        evaluate_all();
    }
    // The certificate attempt's compensated tier at the point (compensated_certificate.hpp): exactly one root of
    // the source in a rectangle about a Newton step from the binary64 point nearest `point`, proved in binary64
    // with every rounding bounded, published at `bits` and meeting the goal; its tries as CompensatedCertificate::
    // certify makes them, counted here. `ahead`, where given and made for this point (look_ahead_binary64), stands
    // for what the first try computes first, which was charged where it was made; every other try is charged a
    // pass made alone (alone_passes). Nothing where the tier is unavailable or declines: the caller's ball
    // certificate (certify) decides then. The rectangle is a certificate of this source like certify's; the
    // controller proves owner identity and disjointness before admitting it.
    //
    // Where the tier on the whole polynomial is unavailable and windows were asked for, the same on the window of
    // the point's cell (piecewise_finisher_windows.hpp): the tier's rectangle is of the cell's own plane, and only
    // what FinisherWindows::published makes of it is a certificate of this source. Not under an absolute
    // tolerance, which that plane's goal would misread.
    std::optional<PiecewiseSourceCertificate> certify_binary64(const acb_t point, const cps_options &options,
                                                               slong bits, const CompensatedAhead *ahead = nullptr) {
        // A goal at or beyond the two-word precision is never within the tier's reach (certify_first): nothing is
        // prepared or charged for it.
        if (!acb_is_finite(point) || acb_is_zero(point) || options.cancelled() ||
            options.bits >= static_cast<uint64_t>(machine::double_double_bits))
            return std::nullopt;
        Root root;
        if (prepare_compensated()) {
            StageTimer timer(statistics.finisher_binary64_ns);
            if (!tries_binary64(*compensated, root, point, options, bits, ahead,
                                static_cast<double>(coefficients.size())))
                return std::nullopt;
            ++statistics.finisher_binary64_proved;
            return PiecewiseSourceCertificate(*this, std::move(root));
        }
        if (!options.absolute_tolerance.zero() || !prepare_windows()) return std::nullopt;
        StageTimer timer(statistics.finisher_binary64_ns);
        auto place = windows->place(point, bits);
        if (!place.cell) return std::nullopt;
        // An entry another cell's tier made is not this tier's, though the point over this cell's rho may have
        // the bits of the point it was made at: it is dropped here, before the tries count or use it.
        if (ahead && ahead->maker != place.cell->identity()) ahead = nullptr;
        if (!tries_binary64(*place.cell->tier, root, place.w.value(), options, bits, ahead,
                            static_cast<double>(place.cell->terms())))
            return std::nullopt;
        auto published = windows->published(root, *place.cell, options, bits);
        if (!published) {
            ++statistics.finisher_window_withheld;
            return std::nullopt;
        }
        ++statistics.finisher_binary64_proved;
        return PiecewiseSourceCertificate(*this, std::move(*published));
    }
    // A look-ahead for the exact binary64 point attempted by the whole tier.
    // The failed evaluation writes an infinite amplification only where the
    // outward bound on max(1,|z|)^degree overflowed.
    bool whole_range_failure(const CompensatedAhead *ahead, const acb_t point, slong bits) const {
        return compensated && ahead && ahead->state == CompensatedAhead::State::Evaluated &&
               !ahead->evaluation.ok && std::isinf(ahead->evaluation.amplification) &&
               ahead->made_for(arf_to_binary64(arb_midref(acb_realref(point)), ARF_RND_NEAR),
                               arf_to_binary64(arb_midref(acb_imagref(point)), ARF_RND_NEAR), bits);
    }
    // The caller has already priced an ordinary ball turn. 'allowance'
    // excludes its fallback price. Try the window here, then at most once at
    // its kernel's Newton point. A refused proof or a rejected owner retires the cell.
    template<class Admit>
    bool try_ball_window(const acb_t point, const cps_options &options, slong bits, double allowance, Admit admit) {
        if (!compensated || !use_windows || !options.absolute_tolerance.zero() ||
            !acb_is_finite(point) || acb_is_zero(point) || options.cancelled()) return false;
        ++statistics.ball_window_queries;
        const double start = counted_work(statistics.work);
        const auto fits = [&](const PiecewiseWork &price) {
            if (counted_work(price) <= allowance - (counted_work(statistics.work) - start)) return true;
            ++statistics.ball_window_price_refusals;
            return false;
        };
        FinisherWindows::Place place;
        if (previous_ball_window) {
            PiecewiseWork lookup;
            lookup.finisher = 3 * operation_weight(bits);
            if (!fits(lookup)) return false;
            place = windows->cached_place(*previous_ball_window, point, bits);
        }
        if (!place.cell) {
            const double terms = static_cast<double>(coefficients.size());
            const double walk = FinisherWindows::search_bound(coefficients.size());
            PiecewiseWork price;
            if (!windows_prepared)
                price.finisher_preparation = compensated_preparation_operations * terms * operation_weight(64);
            price.finisher_preparation += FinisherWindows::cell_preparation_operations * terms *
                operation_weight(machine::double_double_bits + machine::binary64_bits);
            price.finisher_machine = alone_passes * terms;
            price.walk = walk;
            if (!fits(price) || !prepare_windows() || options.cancelled()) return false;
            statistics.work.walk += walk;
            place = windows->place(point, bits, true);
            if (!place.cell) return false;
            previous_ball_window = place.cell->identity();
        }
        auto &cell = *place.cell;
        if (cell.ball_trial_closed || options.cancelled()) return false;
        PiecewiseWork pass;
        pass.finisher_machine = alone_passes * static_cast<double>(cell.terms());
        if (!fits(pass)) return false;
        ++statistics.ball_window_attempts;
        ++statistics.finisher_binary64_asked;
        ++statistics.finisher_binary64_tries;
        statistics.work.finisher_machine += pass.finisher_machine;
        StageTimer timer(statistics.finisher_binary64_ns);
        Root root;
        CompensatedRetry retry;
        bool proved = cell.tier->certify_first(root, place.w.value(), options, bits, nullptr, nullptr, retry);
        if (!proved && retry.available && !options.cancelled() && fits(pass)) {
            ++statistics.ball_window_attempts;
            ++statistics.finisher_binary64_tries;
            statistics.work.finisher_machine += pass.finisher_machine;
            CompensatedRetry unused;
            proved = cell.tier->certify_again(root, retry, options, bits, nullptr, unused);
        }
        if (proved) {
            if (auto mapped = windows->published(root, cell, options, bits)) {
                ++statistics.finisher_binary64_proved;
                if (!options.cancelled() && admit(PiecewiseSourceCertificate(*this, std::move(*mapped)))) {
                    ++statistics.ball_window_admitted;
                    ++statistics.finisher_binary64_certificates;
                    return true;
                }
            } else {
                ++statistics.finisher_window_withheld;
            }
        }
        cell.ball_trial_closed = true;
        ++statistics.ball_window_closed;
        return false;
    }
    // The linear model the ball certificate is made on: the input's value and derivative at the point's midpoint c,
    // in the coordinate w of the disc |z - c| <= r, r = 2^(4 - goal bits) times an upper bound of |c|; its error
    // E the coefficient bound of Taylor's remainder on that disc (PolynomialLinearRemainder: for |z - c| <= r,
    // |p(z) - p(c) - p'(c) (z - c)| <= (|z - c|^2 / 2) sum j (j - 1) |a_j| (|c| + r)^(j - 2), which at |z - c| = r
    // is E). Nothing where the point is not finite, is zero, or the evaluation fails. certify's first step, and
    // public for the test of what smaller_model says of it.
    std::optional<RootModel> linear_model(const acb_t point, const cps_options &options, slong bits) {
        if (!acb_is_finite(point) || acb_is_zero(point)) return std::nullopt;
        RootModel model;
        acb_get_mid(model.center.value(),point);
        upper(model.radius.value(),model.center.value());
        arb_mul_2exp_si(model.radius.value(),model.radius.value(),-static_cast<slong>(options.bits)+4);
        ComplexBall value,derivative,linear;
        if (!evaluate(value.value(),derivative.value(),model.center.value(),bits)) return std::nullopt;
        prepare_cache(bits).remainder.linear_remainder(model.error.value(),model.center.value(),model.radius.value());
        acb_poly_set_coeff_acb(model.polynomial.value(),0,value.value());
        acb_mul_arb(linear.value(),derivative.value(),model.radius.value(),bits);
        acb_poly_set_coeff_acb(model.polynomial.value(),1,linear.value());
        return model;
    }
    // linear_model's model on the disc of radius r 2^-shrink (shrink >= 0), as a model that says where its error
    // is small: with h = z - c the remainder is h^2 times a function bounded by E / r^2 on the disc (the line
    // above, which bounds it by |h|^2 and not by r^2 alone), so in the coordinate w = h / r it is w^2 H(w),
    // |H| <= E on |w| <= 1: RootModel's Taylor provenance of order 2 with no band error. restricted_root_model then
    // gives the same function in the smaller disc's coordinate, with E 4^-shrink for its bound there, and
    // root_model_error takes the bound at a rectangle's own distance from the centre. Checked against exact
    // arithmetic (tests/test_piecewise_cluster_jets.cpp).
    static RootModel smaller_model(const RootModel &linear, slong shrink, slong bits) {
        if (shrink < 0) throw std::invalid_argument("a smaller model's shrink is not negative");
        RootModel taylor = linear;
        taylor.taylor_model_error = taylor.error;
        arb_zero(taylor.omitted_band_error.value());
        taylor.taylor_error_order = 2;
        RealBall fraction;
        arb_one(fraction.value());
        arb_mul_2exp_si(fraction.value(), fraction.value(), -shrink);
        return restricted_root_model(taylor, fraction, bits);
    }
  private:
    // The remainder on the first rectangle of certify_smaller's model against the linear side there, in bits: an
    // eighth. certify_root_model refuses for the remainder at a quarter; the factor two between is for the
    // rectangle as published (its ends are rounded outward) and for the logarithms' rounding.
    static constexpr slong smaller_rectangle_margin_bits = 3;
    // A rectangle's first half-width is 2^-(goal + 5) of the modulus (goal_half_width), 2^-9 of the model's disc
    // (linear_model's radius has 2^(4 - goal)), and its farthest point is sqrt 2 of that from the centre: the
    // remainder there is at most 2 * 2^-18 = 2^-17 of the disc's bound, by its order 2.
    static constexpr slong first_rectangle_bits = 9, first_remainder_bits = 17;
    // Bits of the arithmetic beyond the smaller goal's that a published rectangle needs: 5 for its half-width
    // below the goal's (goal_half_width) and 8 so that an end rounded outward at the precision moves it by less
    // than 2^-8 of that. A guide: nearer the limit certify_root_model refuses for rounding itself.
    static constexpr slong smaller_rectangle_room_bits = 13;
    // The same two evaluations on a smaller rectangle (the study's switch `smaller_rectangle`). The linear
    // certificate's remainder bound over its whole disc does not know the root: beside a cluster, where the
    // derivative at the root is far smaller than the coefficients' second-derivative bound, it exceeds the
    // linear side on the goal's rectangle at any precision. But the remainder falls with the square of the
    // distance and the linear side with the distance, so on a rectangle 2^-k of the goal's the remainder is no
    // obstacle for k large enough, and what is left to ask is whether the candidate is that near its root and the
    // arithmetic that fine, which is what a Newton step on the input and the round's precision give.
    //
    // What is proved: the model is smaller_model's (the same function, a valid bound: above) and the certificate
    // is certify_root_model's on it, for options that ask k more bits, so the rectangle it publishes meets that
    // goal and with it the caller's. Only for a relative goal (with an absolute tolerance the first rectangle is
    // the tolerance's, which a smaller disc may not hold).
    //
    // k is a guide, the least for which the remainder on the first rectangle is an eighth of the linear side:
    // with L the lower bound of the linear coefficient, E 4^-k 2^-17 <= L 2^-k 2^-9 2^-3, k >= log2(E / L) - 5.
    std::optional<PiecewiseSourceCertificate> certify_smaller(const RootModel &linear, const cps_options &options,
                                                              slong bits) {
        if (!options.absolute_tolerance.zero()) return std::nullopt;
        Magnitude slope, error;
        acb_get_mag_lower(slope.value(), linear.polynomial.value()->coeffs + 1);
        arb_get_mag(error.value(), linear.error.value());
        if (mag_is_zero(slope.value()) || mag_is_zero(error.value()) || !mag_is_finite(error.value()) ||
            !mag_is_finite(slope.value())) return std::nullopt;
        const double excess = mag_get_d_log2_approx(error.value()) - mag_get_d_log2_approx(slope.value());
        if (!std::isfinite(excess)) return std::nullopt;
        const double least = std::ceil(excess) + static_cast<double>(smaller_rectangle_margin_bits +
                                                                      first_rectangle_bits - first_remainder_bits);
        // Beyond what the precision can publish: left to a higher precision.
        if (least > static_cast<double>(bits)) return std::nullopt;
        const slong shrink = std::max<slong>(0, static_cast<slong>(least));
        // In uint64_t, saturating at UINT64_MAX (above any precision): a slong sum overflowed within 13 + shrink of 2^63.
        const uint64_t needed = resources::add(resources::add(options.bits, static_cast<uint64_t>(shrink)),
                                               static_cast<uint64_t>(smaller_rectangle_room_bits));
        if (needed > static_cast<uint64_t>(std::max<slong>(bits, 0))) return std::nullopt;
        ++statistics.finisher_smaller_asked;
        const RootModel smaller = smaller_model(linear, shrink, bits);
        cps_options finer = options;
        finer.bits = options.bits + static_cast<uint64_t>(shrink);
        Root proved;
        ComplexBall zero;
        if (!certify_root_model(proved,smaller,zero.value(),finer,bits,nullptr,nullptr,nullptr,nullptr,0,false,
                                &statistics.work.certificate)) return std::nullopt;
        ++statistics.finisher_smaller_proved;
        proved.certificate="original-coefficient disk evaluation and second-derivative Taylor remainder";
        return PiecewiseSourceCertificate(*this, std::move(proved));
    }
  public:
    std::optional<PiecewiseSourceCertificate> certify(const acb_t point,const cps_options &options,slong bits) {
        if (!acb_is_finite(point) || acb_is_zero(point) || options.cancelled()) return std::nullopt;
        Root root;
        auto made = linear_model(point, options, bits);
        if (!made) return std::nullopt;
        const RootModel &model = *made;
        ComplexBall zero;
        ChartFailure failure = ChartFailure::Candidate;
        if (certify_root_model(root,model,zero.value(),options,bits,&failure,nullptr,nullptr,nullptr,0,false,
                                &statistics.work.certificate)) {
            root.certificate="original-coefficient disk evaluation and second-derivative Taylor remainder";
            return PiecewiseSourceCertificate(*this, std::move(root));
        }
        if (smaller_rectangle && failure == ChartFailure::ModelRemainder && !options.cancelled())
            if (auto proved = certify_smaller(model, options, bits)) return proved;
        // The linear certificate's remainder is the second derivative's bound on the disc, about (n r / |c|)^2 of
        // the terms' sizes whatever the root is, and the goal's rectangle is no smaller than the disc allows: a
        // root whose condition number is above about 2^(goal bits - 10) / n^2 is refused for the remainder at any
        // precision. A model of order jet_order on a disc of the same size (its radius the next power of two) has
        // a remainder of order jet_order + 1 in n r / |c|, and its own proof (jet_model.hpp). Only where the
        // linear one was refused for its remainder: a refusal for rounding or for the candidate is not cured by
        // the order.
        if (jet_order < 2 || failure != ChartFailure::ModelRemainder || options.cancelled()) return std::nullopt;
        auto &prepared = prepare_cache(bits);
        const slong degree = static_cast<slong>(coefficients.size()) - 1;
        const slong order = std::min(jet_order, degree);
        if (order < 2) return std::nullopt;
        if (!prepared.jets) {
            StageTimer preparation(statistics.finisher_preparation_ns);
            ComplexPolynomial enclosed;
            ComplexBall coefficient;
            for (size_t i = 0; i < coefficients.size(); ++i) {
                coefficients[i].enclose(coefficient.value(), bits);
                acb_poly_set_coeff_acb(enclosed.value(), static_cast<slong>(i), coefficient.value());
            }
            if (acb_poly_degree(enclosed.value()) < 1) return std::nullopt;
            prepared.jets = std::make_unique<PiecewiseJetSource>(std::move(enclosed), bits);
            // An enclosure and a polynomial a Taylor coefficient: charged as the cache's own preparation is.
            statistics.work.finisher_preparation += preparation_operations * static_cast<double>(order + 2) *
                                                    static_cast<double>(coefficients.size()) * operation_weight(bits);
        }
        Magnitude size;
        arb_get_mag(size.value(), model.radius.value());
        if (mag_is_zero(size.value()) || !mag_is_finite(size.value())) return std::nullopt;
        const slong radius_log2 = static_cast<slong>(std::ceil(mag_get_d_log2_approx(size.value())));
        ++statistics.finisher_jet_asked;
        statistics.work.finisher += static_cast<double>(order + 1) * static_cast<double>(coefficients.size()) *
                                    operation_weight(bits);
        const auto longer = prepared.jets->model(model.center.value(), radius_log2, order);
        if (!longer) return std::nullopt;
        Root proved;
        if (!certify_root_model(proved,*longer,zero.value(),options,bits,nullptr,nullptr,nullptr,nullptr,0,false,
                                &statistics.work.certificate)) return std::nullopt;
        ++statistics.finisher_jet_proved;
        proved.certificate="original-coefficient block evaluation of a Taylor jet and its integral remainder";
        return PiecewiseSourceCertificate(*this, std::move(proved));
    }
};

} // namespace certpolysolve::detail
