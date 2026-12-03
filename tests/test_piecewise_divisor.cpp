// The piecewise models about another divisor than the band's lowest index (PiecewiseRootConfig::middle_divisor,
// piecewise_models.cpp, "The divisor"): the envelope's two helpers against direct scans; every coefficient of such a
// model against the direct sum of the band's binomial series; the model against the input itself at the chart's
// centre, edges and interior, within its own error bound, with a control that must fail (the same comparison with
// the divisor off by one); whole solves, of all roots and of the real roots by the axis charts, with the switch on
// against off; half the charts on the rings that take another divisor (divisor_half_charts), ring by ring and in
// whole solves; the round's whole work for its last cohort (finisher_round_end_whole) and the search's quarter
// (deflation_share_follows_density), which half the charts needs; and the two-sided rows split across workers, with
// the same models and counted work at one worker and at three.
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "numeric/models/coefficient_envelope.hpp"
#include "exact_winding_api.hpp"
#include "core/heuristics.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "platform/parallel.hpp"
#include <flint/fmpq.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <vector>

namespace d = certpolysolve::detail;
using reference::require;

namespace {
// The height (a power of two) of coefficient j: a concave profile about `peak` with second difference -1/`spread`,
// so that at 16 model bits the bands hold a few hundred terms and most rings are thin.
slong height(slong j, slong peak, slong spread) { return -((j - peak) * (j - peak)) / (2 * spread); }

// Coefficient j of the fixture: a small Gaussian integer (never zero at the ends) times 2^height.
void coefficient(acb_t out, slong j, slong degree, bool real) {
    slong re = j % 7 - 3, im = real ? 0 : j % 5 - 2;
    if (j == 0 || j == degree || (real && re == 0)) re = 1, im = 0;
    acb_set_si_si(out, re, im);
    acb_mul_2exp_si(out, out, height(j, degree / 2, 128));
}
reference::Rational rational(slong mantissa, slong exponent) { return reference::Rational(mantissa) * reference::power2(static_cast<int>(exponent)); }

// ------------------------------------------------------------------------------------------- the envelope
// least_bound against a scan of the band's largest envelope term over the interval, and middle_of_largest against a
// scan of the terms within the margin.
void envelope_helpers() {
    constexpr slong degree = 600;
    d::ComplexPolynomial p;
    d::ComplexBall c;
    for (slong j = 0; j <= degree; ++j) {
        coefficient(c.value(), j, degree, false);
        acb_poly_set_coeff_acb(p.value(), j, c.value());
    }
    const d::CoefficientEnvelope envelope(p.value());
    const auto heights = envelope.negative_heights(degree); // minus the hull's height, a double an index
    size_t checked = 0, endpoint = 0, interior = 0, too_large = 0;
    for (const double centre : {-1.2, -0.6, -0.1, 0.0, 0.15, 0.7, 1.3})
        for (const double half : {0.01, 0.05, 0.3})
            for (const slong lo : {slong(0), slong(180), slong(260)})
                for (const slong hi : {slong(340), slong(420), slong(600)})
                    for (const slong shift : {lo, (lo + hi) / 2, (3 * lo + hi) / 4, hi}) {
                        d::RealBall inner, outer, least;
                        arb_set_d(inner.value(), centre - half);
                        arb_set_d(outer.value(), centre + half);
                        arb_one(least.value());
                        arb_mul_2exp_si(least.value(), least.value(), 1);
                        arb_pow(inner.value(), least.value(), inner.value(), 96); // 2^(centre - half)
                        arb_pow(outer.value(), least.value(), outer.value(), 96);
                        envelope.least_bound(least.value(), lo, hi, inner.value(), outer.value(), shift, 0);
                        const double claimed = std::log2(arf_get_d(arb_midref(least.value()), ARF_RND_NEAR)) -
                                               std::log2(static_cast<double>(hi - lo + 1));
                        double scanned = std::numeric_limits<double>::infinity();
                        bool at_end = false;
                        for (int k = 0; k <= 64; ++k) {
                            const double x = centre - half + 2 * half * k / 64;
                            double largest = -std::numeric_limits<double>::infinity();
                            for (slong j = lo; j <= hi; ++j)
                                largest = std::max(largest, -heights[static_cast<size_t>(j)] + (j - shift) * x);
                            if (largest < scanned) scanned = largest, at_end = k == 0 || k == 64;
                        }
                        require(claimed <= scanned + 1e-6, "least_bound exceeds the band's largest term at a radius of the interval");
                        // Tight to the rounding of its exponent where the least value is at an end of the interval.
                        if (at_end) require(claimed > scanned - 1 - 1e-6, "least_bound is not the band's least value at the interval's end"), ++endpoint;
                        else ++interior;
                        too_large += claimed + 2 > scanned + 1e-6; // four times the bound would not be one
                        ++checked;
                    }
    // 756 cases: the least value at an end of the interval on 712 of them and inside it on 44.
    require(checked == 7 * 3 * 3 * 3 * 4 && endpoint > 50 && interior > 20, "the envelope fixture missed a case of least_bound");
    require(too_large > checked / 2, "the scan could not have refuted a bound four times too large");
    // The middle of the terms within a margin of the largest: the profile is symmetric about 300.
    d::RealBall one, radius;
    arb_one(one.value());
    for (const slong margin : {slong(1), slong(8), slong(16)}) {
        const slong middle = envelope.middle_of_largest(100, 500, one.value(), margin);
        // The small integers' sizes (one to three bits) move the hull's ends of a margin by a few indices.
        require(std::abs(middle - 300) <= 6, "the middle of a symmetric profile's largest terms is not its peak");
        slong first = 500, last = 100;
        for (slong j = 100; j <= 500; ++j)
            if (-heights[static_cast<size_t>(j)] >= -heights[300] - static_cast<double>(margin)) first = std::min(first, j), last = std::max(last, j);
        require(last - first >= 20, "the fixture's margin holds too few terms to test the middle");
    }
    arb_set_d(radius.value(), 1.5); // at radius 1.5 the largest term has moved up by 128 log2(1.5), about 75 indices
    const slong moved = envelope.middle_of_largest(100, 500, radius.value(), 8);
    require(moved > 360 && moved < 390, "the middle of the largest terms did not follow the radius");
    require(envelope.middle_of_largest(100, 320, radius.value(), 8) <= 320 && envelope.middle_of_largest(100, 320, radius.value(), 8) >= 300,
            "the middle of the largest terms left its band");
}

// ------------------------------------------------------------------------------------------- the models
// Every model of the charts on the positive and negative real axes and the positive imaginary axis.
struct ModelCounts { size_t models = 0, shifted = 0, refuted_wrong_divisor = 0; };
ModelCounts models_against_the_input(bool middle, bool fixed_fft) {
    constexpr slong degree = 600, precision = 256, wide = 2048;
    d::ComplexPolynomial input;
    d::ComplexBall c;
    for (slong j = 0; j <= degree; ++j) {
        coefficient(c.value(), j, degree, false);
        acb_poly_set_coeff_acb(input.value(), j, c.value());
    }
    auto config = d::maintained_piecewise_config();
    config.error_components = true;
    config.source_finisher = false;
    config.fixed_fft = fixed_fft;
    config.middle_divisor = middle;
    d::PiecewiseRootStatistics stats;
    cps_options options;
    ModelCounts counts;
    const auto inspect = [&](const d::RootModel &model) {
        const slong l = model.lower_index, u = model.upper_index, divisor = model.divisor_index();
        require(l <= divisor && divisor <= u, "a model's divisor is outside its band");
        require(arb_is_finite(model.error.value()) && arb_is_finite(model.taylor_model_error.value()),
                "a model was published without a proved error");
        const slong local_degree = acb_poly_degree(model.polynomial.value());
        ++counts.models;
        counts.shifted += model.divisor_shift != 0;
        // (1) The coefficients: sum over the band of 2^-s a_k C(k - d, t) c^(k - d - t) R^t, each term by its own
        // recurrence in t, at 2,048 bits; then the rows beyond the model's degree against its stored tail. The tail
        // is proved as a bound on the sum of the terms' sizes over those rows (a geometric series from the first),
        // which is more than the sizes of the rows' sums: 48 rows of the terms' sizes must be below it too. (A ratio
        // that forgot the negative powers passes the weaker comparison and fails this one.)
        const slong rows = local_degree + 48;
        std::vector<d::ComplexBall> sums(static_cast<size_t>(rows) + 1);
        d::RealBall sizes; // a lower bound of the sum, over the rows beyond the degree, of the terms' sizes
        d::Float lower;
        d::ComplexBall term, step;
        d::RealBall factor;
        acb_inv(step.value(), model.center.value(), wide);
        acb_mul_arb(step.value(), step.value(), model.radius.value(), wide); // R / c
        for (slong k = l; k <= u; ++k) {
            acb_poly_get_coeff_acb(term.value(), input.value(), k);
            if (acb_is_zero(term.value())) continue;
            d::ComplexBall power;
            acb_set(power.value(), model.center.value());
            acb_pow_si(power.value(), power.value(), k - divisor, wide);
            acb_mul(term.value(), term.value(), power.value(), wide);
            acb_mul_2exp_si(term.value(), term.value(), -model.scale);
            for (slong t = 0; t <= rows; ++t) {
                acb_add(sums[static_cast<size_t>(t)].value(), sums[static_cast<size_t>(t)].value(), term.value(), wide);
                if (t > local_degree) {
                    acb_get_abs_lbound_arf(lower.value(), term.value(), wide);
                    arb_add_arf(sizes.value(), sizes.value(), lower.value(), wide);
                }
                acb_mul(term.value(), term.value(), step.value(), wide);
                acb_mul_si(term.value(), term.value(), k - divisor - t, wide);
                acb_div_si(term.value(), term.value(), t + 1, wide);
            }
        }
        d::RealBall tail, size;
        d::Float upper;
        for (slong t = 0; t <= rows; ++t) {
            if (t <= local_degree) {
                acb_poly_get_coeff_acb(c.value(), model.polynomial.value(), t);
                require(acb_overlaps(c.value(), sums[static_cast<size_t>(t)].value()),
                        "a model's coefficient is not the band's binomial series' at its divisor");
            } else {
                acb_get_abs_ubound_arf(upper.value(), sums[static_cast<size_t>(t)].value(), wide);
                arb_set_arf(size.value(), upper.value());
                arb_add(tail.value(), tail.value(), size.value(), wide);
            }
        }
        require(arb_le(tail.value(), model.taylor_model_error.value()), "a model's stored tail is below 48 of its omitted rows");
        if (model.taylor_error_order == local_degree + 1)
            require(arb_le(sizes.value(), model.taylor_model_error.value()),
                    "a model's stored tail is below the sizes of the terms of 48 of its omitted rows");
        require(model.taylor_error_order == local_degree + 1 || !model.divisor_shift, "a series' tail does not start after its last row");
        // (2) The input itself: p(z) / (z^d 2^s) against the model near the chart's edge (|w| = 1023/1024, on both
        // sides along the radius and across it) and inside, within the error the certificates would use at that
        // point; and the same with d + 1 for d, which must not hold. z is an exact point (a ball evaluation of a
        // polynomial of this degree at a ball loses every bit: a rectangle widens at each product), and w is what
        // the chart's own centre and radius make of it.
        bool wrong_divisor_refuted = false;
        for (slong radial_shift : {0, -1, -3})
            for (unsigned direction = 0; direction < 4; ++direction) {
                d::ComplexBall w, z, source, value, midpoint, monomial, difference;
                acb_set_si_si(w.value(), direction == 0 ? 1 : direction == 2 ? -1 : 0, direction == 1 ? 1 : direction == 3 ? -1 : 0);
                acb_mul_2exp_si(w.value(), w.value(), radial_shift);
                if (radial_shift == 0) {
                    acb_mul_si(w.value(), w.value(), 1023, wide);
                    acb_mul_2exp_si(w.value(), w.value(), -10);
                }
                acb_mul_arb(z.value(), w.value(), model.radius.value(), wide);
                acb_add(z.value(), z.value(), model.center.value(), wide);
                acb_get_mid(z.value(), z.value());
                acb_sub(w.value(), z.value(), model.center.value(), wide);
                acb_div_arb(w.value(), w.value(), model.radius.value(), wide);
                acb_poly_evaluate(source.value(), input.value(), z.value(), wide);
                acb_poly_evaluate(value.value(), model.polynomial.value(), w.value(), wide);
                acb_get_mid(midpoint.value(), value.value());
                d::RealBall bound = d::root_model_error(model, z.value(), wide);
                d::RealBall real_radius, imag_radius, residual;
                arb_get_rad_arb(real_radius.value(), acb_realref(value.value()));
                arb_get_rad_arb(imag_radius.value(), acb_imagref(value.value()));
                arb_add(bound.value(), bound.value(), real_radius.value(), wide);
                arb_add(bound.value(), bound.value(), imag_radius.value(), wide);
                for (const slong offset : {slong(0), slong(1)}) {
                    acb_pow_si(monomial.value(), z.value(), divisor + offset, wide);
                    acb_div(difference.value(), source.value(), monomial.value(), wide);
                    acb_mul_2exp_si(difference.value(), difference.value(), -model.scale);
                    acb_sub(difference.value(), difference.value(), midpoint.value(), wide);
                    if (offset == 0) {
                        acb_get_abs_ubound_arf(upper.value(), difference.value(), wide);
                        arb_set_arf(residual.value(), upper.value());
                        require(arb_le(residual.value(), bound.value()), "the input lies outside a model's error bound at a point of its chart");
                    } else {
                        acb_get_abs_lbound_arf(upper.value(), difference.value(), wide);
                        arb_set_arf(residual.value(), upper.value());
                        wrong_divisor_refuted |= arb_gt(residual.value(), bound.value());
                    }
                }
            }
        counts.refuted_wrong_divisor += wrong_divisor_refuted;
        return true;
    };
    require(d::piecewise_root_models(input.value(), 16, precision, options, stats, inspect,
                [](const auto &m) { return arb_is_zero(acb_imagref(m.center.value())) ||
                                           (arb_is_zero(acb_realref(m.center.value())) && arb_is_positive(acb_imagref(m.center.value()))); },
                config),
            "the model construction failed");
    require(counts.models > 20, "the fixture has too few rings");
    require(stats.divisor_models == counts.shifted, "the count of models about another divisor is not the models'");
    return counts;
}

// ------------------------------------------------------------------------------------------- whole solves
// The roots of two results, one for one: every box of each overlaps one of the other.
void same_roots(const cps_result &a, const cps_result &b, const char *what) {
    require(a.goal_met && b.goal_met && a.roots.size() == b.roots.size(), what);
    for (const auto *pair : {&a, &b}) {
        const auto &from = *pair, &to = pair == &a ? b : a;
        for (const auto &r : from.roots) {
            size_t overlapping = 0;
            for (const auto &s : to.roots) overlapping += acb_overlaps(r.box.value(), s.box.value()) != 0;
            require(overlapping >= 1, what);
        }
    }
}
void whole_solves() {
    constexpr slong degree = 600;
    reference::ComplexPolynomial complex_input;
    reference::Polynomial real_input;
    for (slong j = 0; j <= degree; ++j) {
        slong re = j % 7 - 3, im = j % 5 - 2;
        if (j == 0 || j == degree) re = 1, im = 0;
        const slong h = height(j, degree / 2, 128);
        complex_input.push_back({rational(re, h), rational(im, h)});
        real_input.push_back(rational(re ? re : 1, h));
    }
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 53;
    {
        const auto input = reference::input(complex_input);
        std::optional<cps_result> off;
        for (const bool middle : {false, true}) {
            auto config = d::maintained_piecewise_config();
            config.regime_exit = false;
            config.middle_divisor = middle;
            d::PiecewiseRootStatistics stats;
            auto result = d::solve_piecewise_roots(d::dense(*input.get()), query, stats, config);
            require(result.goal_met && result.roots.size() == static_cast<size_t>(degree), "a whole solve did not certify every root");
            require((stats.divisor_models > stats.models / 2) == middle, "the switch did not decide the models' divisor");
            if (middle) same_roots(*off, result, "the roots with the divisor's switch on are not those with it off");
            else off.emplace(std::move(result));
        }
    }
    {
        // Three planted real roots, two of them negative: the axis charts read p's sign on the negative axis from the
        // model's through the divisor's parity.
        const std::vector<reference::Rational> planted{reference::Rational(-3) / 2, reference::Rational(-5) / 8, reference::Rational(9) / 8};
        for (const auto &root : planted) real_input = reference::multiply(real_input, {-root, 1});
        const auto input = reference::input(real_input);
        std::optional<cps_result> off;
        for (const bool middle : {false, true}) {
            auto config = d::maintained_piecewise_config();
            config.axis_only = true;
            config.axis_rounds = d::heuristics::axis_attempt_rounds;
            config.middle_divisor = middle;
            d::PiecewiseRootStatistics stats;
            auto result = d::solve_piecewise_roots(d::dense(*input.get()), query, stats, config);
            require(result.goal_met, "the axis charts did not answer the real fixture");
            require((stats.divisor_models > 0) == middle, "the switch did not reach the axis charts' models");
            for (const auto &root : planted) {
                d::Rational exact;
                fmpq_set_str(exact.value(), root.str().c_str(), 10);
                size_t holding = 0;
                for (const auto &r : result.roots) holding += arb_contains_fmpq(acb_realref(r.box.value()), exact.value()) != 0;
                require(holding == 1, "a planted real root is not in exactly one of the axis charts' answers");
            }
            if (middle) same_roots(*off, result, "the real roots with the divisor's switch on are not those with it off");
            else off.emplace(std::move(result));
        }
    }
}

// ------------------------------------------------------------------------------------------- half the charts
// divisor_half_charts on the fixture of the whole solves: every ring that takes another divisor has half the charts
// it has with the switch off, and a proved coverage there (a proposal radius in (0, 1), wider than at the full
// density, since the centres are farther apart); every other ring has the same charts; and a whole solve has the same
// roots with the switch on as off, with fewer models.
void half_charts() {
    constexpr slong degree = 600, precision = 256;
    d::ComplexPolynomial input;
    d::ComplexBall c;
    for (slong j = 0; j <= degree; ++j) {
        coefficient(c.value(), j, degree, false);
        acb_poly_set_coeff_acb(input.value(), j, c.value());
    }
    struct RingCharts { size_t charts = 0; bool shifted = false; double proposal = 0; };
    const auto rings_of = [&](bool half) {
        auto config = d::maintained_piecewise_config();
        config.divisor_half_charts = half;
        d::PiecewiseRootStatistics stats;
        cps_options options;
        std::map<long long, RingCharts> rings; // by the mid-radius (every chart's centre modulus), in 2^-20 octaves
        require(d::piecewise_root_models(input.value(), 16, precision, options, stats,
                    [&](const d::RootModel &model) {
                        d::RealBall modulus;
                        acb_abs(modulus.value(), model.center.value(), precision);
                        const double gamma = arf_get_d(arb_midref(modulus.value()), ARF_RND_NEAR);
                        auto &ring = rings[std::llround(std::log2(gamma) * 1048576.0)];
                        ++ring.charts;
                        ring.shifted = model.divisor_shift != 0;
                        ring.proposal = arf_get_d(arb_midref(model.proposal_radius.value()), ARF_RND_NEAR);
                        return true;
                    },
                    [](const d::RootModel &) { return true; }, config),
                "the model construction failed");
        return rings;
    };
    const auto full = rings_of(false), half = rings_of(true);
    require(full.size() == half.size(), "the switch changed the rings");
    size_t shifted = 0, other = 0;
    for (const auto &[key, f] : full) {
        const auto found = half.find(key);
        require(found != half.end(), "a ring is missing with the switch on");
        const auto &h = found->second;
        require(h.shifted == f.shifted, "the switch changed a ring's divisor");
        if (f.shifted) {
            ++shifted;
            require(2 * h.charts == f.charts && f.charts >= 128, "a ring that takes another divisor did not have half its charts");
            require(h.proposal > 0 && h.proposal < 1 && f.proposal > 0 && h.proposal > f.proposal,
                    "the coverage of a ring with half its charts was not proved, or not wider");
        } else {
            ++other;
            require(h.charts == f.charts && h.proposal == f.proposal, "the switch changed a ring that keeps the band's lowest divisor");
        }
    }
    require(shifted > 0 && other > 0, "the fixture does not have both kinds of ring");
    // Whole solves, as whole_solves does them, with the switch off and on.
    reference::ComplexPolynomial complex_input;
    for (slong j = 0; j <= degree; ++j) {
        slong re = j % 7 - 3, im = j % 5 - 2;
        if (j == 0 || j == degree) re = 1, im = 0;
        const slong h = height(j, degree / 2, 128);
        complex_input.push_back({rational(re, h), rational(im, h)});
    }
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 53;
    const auto exact = reference::input(complex_input);
    std::optional<cps_result> off;
    uint64_t off_models = 0;
    for (const bool on : {false, true}) {
        auto config = d::maintained_piecewise_config();
        config.regime_exit = false;
        config.divisor_half_charts = on;
        d::PiecewiseRootStatistics stats;
        auto result = d::solve_piecewise_roots(d::dense(*exact.get()), query, stats, config);
        require(result.goal_met && result.roots.size() == static_cast<size_t>(degree), "a whole solve with half the charts did not certify every root");
        if (on) {
            require(stats.models < off_models, "half the charts did not build fewer models");
            same_roots(*off, result, "the roots with half the charts are not those with the full density");
        } else {
            off_models = stats.models;
            off.emplace(std::move(result));
        }
    }
}

// finisher_round_end_whole, which divisor_half_charts needs: the finisher's cohort at a round's end may spend the
// round's whole counted work, not its models' alone, which half the charts halves. On an elliptic input of degree
// 769 at a 100-bit goal, the cohort given the models' work stops after a few evaluations and the solve takes a
// second round for the roots it left; with the whole work it certifies every root in the first, as the full density
// does. The control: with the switch off the same solve takes a second round, so the fixture still reaches the case.
// The input is (a_j + i b_j) sqrt(C(769, j)), a_j and b_j in -3..3 from a linear congruential generator, the square
// roots by the ratio recurrence in binary64 (each operation correctly rounded, so the input is the same everywhere),
// each coefficient taken exactly as the dyadic number that binary64 value is.
void round_end_whole() {
    constexpr slong degree = 769;
    reference::ComplexPolynomial complex_input;
    uint64_t state = 1;
    double magnitude = 1;
    for (slong j = 0; j <= degree; ++j) {
        state = 6364136223846793005ULL * state + 1442695040888963407ULL;
        slong re = static_cast<slong>((state >> 33) % 7) - 3, im = static_cast<slong>((state >> 45) % 7) - 3;
        if (re == 0 && im == 0) re = 1;
        int exponent = 0;
        const auto mantissa = static_cast<slong>(std::ldexp(std::frexp(magnitude, &exponent), 53));
        complex_input.push_back({rational(re * mantissa, exponent - 53), rational(im * mantissa, exponent - 53)});
        if (j < degree) magnitude *= std::sqrt(static_cast<double>(degree - j) / static_cast<double>(j + 1));
    }
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 100;
    const auto exact = reference::input(complex_input);
    for (const bool whole : {true, false}) {
        auto config = d::maintained_piecewise_config();
        require(config.divisor_half_charts && config.finisher_round_end_whole,
                "the recipe no longer has half the charts with the round's whole work for its last cohort");
        config.regime_exit = false;
        config.finisher_round_end_whole = whole;
        d::PiecewiseRootStatistics stats;
        auto result = d::solve_piecewise_roots(d::dense(*exact.get()), query, stats, config);
        require(result.goal_met && result.roots.size() == static_cast<size_t>(degree),
                "a solve with half the charts did not certify every root");
        if (whole)
            require(stats.rounds == 1, "with the round's whole work the last cohort did not finish the first round");
        else
            require(stats.rounds >= 2, "the fixture no longer needs the round's whole work for its last cohort");
    }
}

// deflation_share_follows_density, which divisor_half_charts needs: in a round that halved a ring's charts, the search
// for missing roots that runs because every owned root is at the goal may spend a quarter of the round's work, not an
// eighth. On Mahler's product prod_(k < 8) (1 + a x^(2^k)), a = -(1 + 2^-20) (degree 255: radial clusters at the
// 2^r-th roots of unity), at a 20-bit goal, the first round leaves 127 roots to the search, which needs about 0.22 of
// that round: with the quarter it seeds them and the solve ends in that round; with the eighth it is cut off, and
// the solve climbs rungs for them. The control: with the switch off the same solve takes more rounds. The margin is
// thin: the search spends about 0.22 of the 0.25 it may (89%, 24 November 2026), so a change that makes this search
// dearer, or this first round cheaper, can fail the first arm without the switch being at fault.
void early_share_follows_density() {
    constexpr int factors = 8;
    constexpr slong degree = (slong{1} << factors) - 1;
    reference::Polynomial input;
    for (slong m = 0; m <= degree; ++m) { // a^(the binary digit sum of m)
        const int digits = std::popcount(static_cast<unsigned long>(m));
        reference::Integer numerator(1);
        for (int k = 0; k < digits; ++k) numerator *= -1048577;
        input.push_back(reference::Rational(numerator) * reference::power2(-20 * digits));
    }
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 20;
    const auto exact = reference::input(input);
    for (const bool follows : {true, false}) {
        auto config = d::maintained_piecewise_config();
        require(config.divisor_half_charts && config.deflation_early_share,
                "the recipe no longer has half the charts with the search's early share");
        config.regime_exit = false;
        config.deflation_share_follows_density = follows;
        d::PiecewiseRootStatistics stats;
        auto result = d::solve_piecewise_roots(d::dense(*exact.get()), query, stats, config);
        uint64_t counted = 0;
        for (const auto &root : result.roots) counted += root.count;
        require(result.goal_met && counted == static_cast<uint64_t>(degree), "a solve of Mahler's product did not certify every root");
        require(stats.divisor_models > 0, "the fixture no longer has a ring that takes another divisor");
        if (follows)
            require(stats.rounds == 1, "with a quarter of the round the search did not finish the first round");
        else
            require(stats.rounds >= 2, "the fixture no longer needs more than an eighth of the round for its search");
    }
}

// ------------------------------------------------------------------------------------------- workers
// The models of the four axis charts of every ring, about the divisor the switch `middle` gives, at 96 model bits,
// built with `workers` (a team of that many, or none at one), with each batch's work as its BatchBoundary announces
// it, its transforms' length S (the residue classes of its rows), and the jobs the split of a Taylor row ran.
struct BuiltModels {
    std::vector<d::RootModel> models;
    std::vector<size_t> batch;           // a model's batch: the number of BatchBoundary steps before it
    std::vector<double> batch_work;      // each BatchBoundary's next_batch_work
    std::vector<uint64_t> batch_classes; // each batch's transform length
    d::PiecewiseRootStatistics stats;
    uint64_t row_jobs = 0;               // SplitSite::TaylorRow's jobs on the team
};
BuiltModels build_models(const acb_poly_t p, unsigned workers, bool middle) {
    auto config = d::maintained_piecewise_config();
    config.middle_divisor = middle;
    require(config.source_finisher, "the recipe no longer announces its batches' work");
    BuiltModels built;
    config.observe_transform = [&built](const d::PiecewiseTransformEvent &event) {
        built.batch_classes.back() = event.length;
    };
    const d::TeamScope team(workers);
    cps_options options;
    d::PiecewiseModelCursor cursor(p, 96, 256, built.stats,
                                   [](const d::RootModel &m) { return arb_is_zero(acb_imagref(m.center.value())) ||
                                                                      arb_is_zero(acb_realref(m.center.value())); },
                                   config);
    for (bool done = false; !done;) {
        switch (cursor.advance(options)) {
        case d::PiecewiseModelStep::Work: break;
        case d::PiecewiseModelStep::BatchBoundary:
            built.batch_work.push_back(cursor.next_batch_work());
            built.batch_classes.push_back(0);
            break;
        case d::PiecewiseModelStep::Model:
            built.models.push_back(cursor.model());
            built.batch.push_back(built.batch_work.size());
            break;
        case d::PiecewiseModelStep::Done: done = true; break;
        case d::PiecewiseModelStep::Refused: throw std::runtime_error("the worker fixture's models were refused");
        }
    }
    built.row_jobs = d::split_jobs()[static_cast<size_t>(d::SplitSite::TaylorRow)];
    return built;
}

// The two-sided rows split as the one-sided ones (piecewise_models.cpp, W9's split): every model's centre, radius,
// errors, indices and coefficient balls the same bits at three workers as at one, as are the counted work, each
// batch's announced work and the counters; and at three, every row of at least 4,096 terms (row_split_min_terms there)
// ran as a job of SplitSite::TaylorRow, of which some are two-sided. Then the same with the switch off, for the
// one-sided rows: the test of the split sites (test_parallel_solves.cpp) solves at 16 model bits, where a class
// holds too few terms for their order to show. The input, Gaussian integers of degree 4,600 with
// ends 1, has rings whose band is the whole polynomial (the roots crowd the unit circle), and those take the divisor.
// The model bits set how many terms a class holds: a ring's S is about 24 (u - l + 1) / (bits + 16), so at 16 bits a
// class has one term below the divisor and one above at most, and the order of two additions to zero is no test. At
// 96 bits S is 1,024 on those rings, about four terms a class, and the test requires a split row with more than 2 S
// terms (some class of three or more).
void two_sided_rows_split() {
    constexpr slong degree = 4600, split_min_terms = 4096;
    d::ComplexPolynomial input;
    d::ComplexBall c;
    for (slong j = 0; j <= degree; ++j) {
        acb_set_si_si(c.value(), j % 7 - 3, j % 5 - 2);
        if (j == 0 || j == degree) acb_one(c.value());
        acb_poly_set_coeff_acb(input.value(), j, c.value());
    }
    for (const bool middle : {true, false}) {
    const auto one = build_models(input.value(), 1, middle), three = build_models(input.value(), 3, middle);
    require(one.models.size() == three.models.size() && one.batch == three.batch &&
                one.batch_work == three.batch_work && one.batch_classes == three.batch_classes,
            "the models or batches differ between one worker and three");
    for (size_t i = 0; i < one.models.size(); ++i) {
        const auto &a = one.models[i], &b = three.models[i];
        require(acb_equal(a.center.value(), b.center.value()) && arb_equal(a.radius.value(), b.radius.value()) &&
                    arb_equal(a.error.value(), b.error.value()) &&
                    arb_equal(a.omitted_band_error.value(), b.omitted_band_error.value()) &&
                    arb_equal(a.taylor_model_error.value(), b.taylor_model_error.value()) &&
                    a.taylor_error_order == b.taylor_error_order && a.lower_index == b.lower_index &&
                    a.upper_index == b.upper_index && a.scale == b.scale && a.divisor_shift == b.divisor_shift,
                "a model's error, tail or indices differ between one worker and three");
        require(acb_poly_equal(a.polynomial.value(), b.polynomial.value()),
                "a model's coefficients differ between one worker and three");
    }
    const auto &s = one.stats, &t = three.stats;
    require(s.work == t.work && s.models == t.models && s.divisor_models == t.divisor_models &&
                s.coefficients == t.coefficients && s.maximum_degree == t.maximum_degree && s.rings == t.rings &&
                s.batches == t.batches && s.fft_transforms == t.fft_transforms &&
                s.construction_units == t.construction_units,
            "the counted work or the counters differ between one worker and three");
    // The rows a batch built are its models' taylor_error_order (they share it), and a row's terms are those below
    // the divisor and those from j = q + t.
    uint64_t long_rows = 0, two_sided = 0, crowded = 0;
    for (size_t i = 0; i < one.models.size(); ++i) {
        if (i && one.batch[i] == one.batch[i - 1]) continue;
        const auto &m = one.models[i];
        const slong q = m.divisor_shift, delta = m.upper_index - m.lower_index;
        const auto classes = static_cast<slong>(one.batch_classes[one.batch[i] - 1]);
        for (slong row = 0; row < m.taylor_error_order; ++row) {
            const slong terms = q + std::max<slong>(0, delta - q - row + 1);
            if (terms < split_min_terms) continue;
            ++long_rows;
            two_sided += q != 0;
            crowded += terms > 2 * classes;
        }
    }
    require(middle ? two_sided > 0 : long_rows > 0 && !two_sided,
            middle ? "no model about another divisor has a row long enough to split"
                   : "with the switch off the fixture lacks a long row, or has one about another divisor");
    require(crowded > 0, "no split row has a class of three terms or more");
    require(one.row_jobs == 0 && three.row_jobs == long_rows,
            "the split of a Taylor row did not run every long row at three workers");
    }
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        envelope_helpers();
        for (const bool fixed : {false, true}) {
            const auto off = models_against_the_input(false, fixed);
            require(off.shifted == 0, "a model left the band's lowest index with the switch off");
            const auto on = models_against_the_input(true, fixed);
            require(on.shifted > on.models / 2 && on.shifted < on.models,
                    "the fixture does not have both thin rings (another divisor) and wide or small ones (the lowest)");
            // The control: with the divisor off by one the same comparison fails on nearly every chart (not on one whose
            // points happen to have z close to 1).
            require(on.refuted_wrong_divisor > on.models * 3 / 4 && off.refuted_wrong_divisor > off.models * 3 / 4,
                    "the comparison with the input could not tell a wrong divisor");
        }
        whole_solves();
        half_charts();
        round_end_whole();
        early_share_follows_density();
        two_sided_rows_split();
        std::cout << "piecewise divisor: envelope helpers, models against the input, whole solves, half the charts, the "
                     "round's whole work for its last cohort, the search's share at half density, workers passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
