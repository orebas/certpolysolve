// The goal's rows (PiecewiseRootConfig::divisor_goal_rows; piecewise_models.cpp, "The goal's rows"): on a ring that
// takes another divisor and whose omitted terms could support the goal, a model's rows go on until its tail at 3/4 of
// the chart's radius is below 2^-(goal bits + 16) of the band's least bound. Checked here on a fixture with
// coefficients of one size (the rings about the unit circle hold the whole polynomial; those beside them do not):
// - with the switch on, every model's rows begin with the rows it has with the switch off, bit for bit, and a model
//   has more rows exactly where the rule says: the omitted terms below the goal's allowance at one of the ring's three
//   radii, the tail at 3/4 of the radius within the allowance and not far within it (a rule that went on too long);
// - a model with more rows is still the band's binomial series (every coefficient against a direct sum at 1,024
//   bits, the stored tail against the sizes of 24 omitted rows' terms) and holds the input within its own error
//   bound at points of its chart;
// - without a goal (model_goal_bits zero), or with one beyond the rung's reach (200 bits at 16 model bits), or on a
//   band shorter than the rule's least (goal_rows_min_terms; 0 in the other checks), the switch changes nothing;
// - whole solves at goals of 16, 53 and 100 bits certify the same roots with the switch on and off, and at 53 bits
//   the finisher is asked for fewer than half as many of them;
// - the state applies the least band where the finisher's binary64 tier is the alternative, and not beyond it;
// - the axis charts of the real-roots route answer a real fixture with the rows on and off, with the same real roots.
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "numeric/models/coefficient_envelope.hpp"
#include "exact_winding_api.hpp"
#include "core/heuristics.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include <flint/fmpq.h>
#include <iostream>
#include <optional>
#include <vector>

namespace d = certpolysolve::detail;
using reference::require;

namespace {
constexpr slong degree = 600, goal_bits = 53, model_bits = 16, margin = model_bits + 16;

// Coefficient j of the fixture: a small Gaussian integer, never zero at the ends. Every coefficient within three
// bits of the others, so on the rings about the unit circle no term is omitted.
void coefficient(slong &re, slong &im, slong j) {
    re = j % 7 - 3, im = j % 5 - 2;
    if (j == 0 || j == degree) re = 1, im = 0;
}

// What the comparison needs of a model, copied out of the stream's frame.
struct Kept {
    d::ComplexBall center;
    d::RealBall radius, tail, error;
    std::vector<d::ComplexBall> coefficients;
    slong lower = 0, upper = 0, divisor = 0, scale = 0, order = 0, shift = 0;
};

// The models of the charts on the real axis and the positive imaginary axis, in the stream's order.
std::vector<Kept> models(const d::ComplexPolynomial &input, bool goal_rows, uint64_t goal, size_t *goal_row_models,
                         slong min_terms = 0) {
    auto config = d::maintained_piecewise_config();
    config.error_components = true;
    config.source_finisher = false;
    config.middle_divisor = true;
    config.divisor_goal_rows = goal_rows;
    config.model_goal_bits = goal;
    config.goal_rows_min_terms = min_terms; // the fixture's bands have 601 terms at most: the rule on every band
    d::PiecewiseRootStatistics stats;
    cps_options options;
    std::vector<Kept> kept;
    require(d::piecewise_root_models(input.value(), model_bits, 256, options, stats,
                [&](const d::RootModel &model) {
                    Kept k;
                    acb_set(k.center.value(), model.center.value());
                    k.radius = model.radius;
                    k.tail = model.taylor_model_error;
                    k.error = model.error;
                    k.lower = model.lower_index, k.upper = model.upper_index, k.divisor = model.divisor_index();
                    k.scale = model.scale, k.order = model.taylor_error_order, k.shift = model.divisor_shift;
                    const slong local = acb_poly_degree(model.polynomial.value());
                    k.coefficients.resize(static_cast<size_t>(local) + 1);
                    for (slong t = 0; t <= local; ++t)
                        acb_poly_get_coeff_acb(k.coefficients[static_cast<size_t>(t)].value(), model.polynomial.value(), t);
                    kept.push_back(std::move(k));
                    return true;
                },
                [](const auto &m) { return arb_is_zero(acb_imagref(m.center.value())) ||
                                           (arb_is_zero(acb_realref(m.center.value())) && arb_is_positive(acb_imagref(m.center.value()))); },
                config),
            "the model construction failed");
    if (goal_row_models) *goal_row_models = stats.goal_row_models;
    return kept;
}

// 2^-(goal + 16) of the band's least bound over the chart's radii, as the builder forms it, and the least of the
// omitted terms' bounds at the ring's inner edge, mid-radius and outer edge (the ring reaches 2 R / 3 either side of
// gamma; the chart's centre has modulus gamma).
void rule_quantities(d::RealBall &allowance, d::RealBall &omitted, const d::CoefficientEnvelope &envelope, const Kept &k) {
    constexpr slong bits = 192;
    d::RealBall gamma, low, high, part, edge;
    acb_abs(gamma.value(), k.center.value(), bits);
    arb_sub(low.value(), gamma.value(), k.radius.value(), bits);
    arb_add(high.value(), gamma.value(), k.radius.value(), bits);
    envelope.least_bound(allowance.value(), k.lower, k.upper, low.value(), high.value(), k.divisor, k.scale);
    arb_mul_2exp_si(allowance.value(), allowance.value(), -(goal_bits + 16));
    arb_pos_inf(omitted.value());
    for (const int side : {-1, 0, 1}) {
        arb_mul_si(edge.value(), k.radius.value(), 2 * side, bits);
        arb_div_ui(edge.value(), edge.value(), 3, bits);
        arb_add(edge.value(), edge.value(), gamma.value(), bits);
        d::RealBall below, above;
        envelope.bound(below.value(), 0, k.lower - 1, edge.value(), k.divisor, k.scale);
        envelope.bound(above.value(), k.upper + 1, degree, edge.value(), k.divisor, k.scale);
        arb_add(below.value(), below.value(), above.value(), bits);
        arb_min(omitted.value(), omitted.value(), below.value(), bits);
    }
}

// The tail at 3/4 of the chart's radius: tail (3/4)^order.
void at_three_quarters(d::RealBall &out, const Kept &k) {
    arb_set_ui(out.value(), 3);
    arb_mul_2exp_si(out.value(), out.value(), -2);
    arb_pow_ui(out.value(), out.value(), static_cast<ulong>(k.order), 192);
    arb_mul(out.value(), out.value(), k.tail.value(), 192);
}

// A model against the band's binomial series at its divisor, summed directly at 1,024 bits, and against the input at
// points of its chart, within the error its certificates would use there.
void against_the_series_and_the_input(const d::ComplexPolynomial &input, const Kept &k) {
    constexpr slong wide = 1024;
    const slong local = static_cast<slong>(k.coefficients.size()) - 1, rows = local + 24;
    std::vector<d::ComplexBall> sums(static_cast<size_t>(rows) + 1);
    d::RealBall sizes;
    d::Float lower, upper;
    d::ComplexBall term, step;
    acb_inv(step.value(), k.center.value(), wide);
    acb_mul_arb(step.value(), step.value(), k.radius.value(), wide); // R / c
    for (slong j = k.lower; j <= k.upper; ++j) {
        acb_poly_get_coeff_acb(term.value(), input.value(), j);
        if (acb_is_zero(term.value())) continue;
        d::ComplexBall power;
        acb_set(power.value(), k.center.value());
        acb_pow_si(power.value(), power.value(), j - k.divisor, wide);
        acb_mul(term.value(), term.value(), power.value(), wide);
        acb_mul_2exp_si(term.value(), term.value(), -k.scale);
        for (slong t = 0; t <= rows; ++t) {
            acb_add(sums[static_cast<size_t>(t)].value(), sums[static_cast<size_t>(t)].value(), term.value(), wide);
            if (t > local) {
                acb_get_abs_lbound_arf(lower.value(), term.value(), wide);
                arb_add_arf(sizes.value(), sizes.value(), lower.value(), wide);
            }
            acb_mul(term.value(), term.value(), step.value(), wide);
            acb_mul_si(term.value(), term.value(), j - k.divisor - t, wide);
            acb_div_si(term.value(), term.value(), t + 1, wide);
        }
    }
    for (slong t = 0; t <= local; ++t)
        require(acb_overlaps(k.coefficients[static_cast<size_t>(t)].value(), sums[static_cast<size_t>(t)].value()),
                "a coefficient of a model with the goal's rows is not the band's binomial series'");
    require(k.order == local + 1, "the tail of a model with the goal's rows does not start after its last row");
    require(arb_le(sizes.value(), k.tail.value()), "the stored tail of a model with the goal's rows is below 24 of its omitted rows");
    // The input at exact points of the chart: on its edge along and across the radius, and at 3/4 and 1/2 of it.
    d::RootModel model;
    acb_set(model.center.value(), k.center.value());
    model.radius = k.radius;
    model.error = k.error;
    model.taylor_model_error = k.tail;
    model.taylor_error_order = k.order;
    model.lower_index = k.lower, model.upper_index = k.upper, model.divisor_shift = k.shift, model.scale = k.scale;
    for (slong t = 0; t <= local; ++t)
        acb_poly_set_coeff_acb(model.polynomial.value(), t, k.coefficients[static_cast<size_t>(t)].value());
    for (const slong numerator : {slong(1023), slong(768), slong(512)})
        for (unsigned direction = 0; direction < 4; ++direction) {
            d::ComplexBall w, z, source, value, midpoint, monomial, difference;
            acb_set_si_si(w.value(), direction == 0 ? 1 : direction == 2 ? -1 : 0, direction == 1 ? 1 : direction == 3 ? -1 : 0);
            acb_mul_si(w.value(), w.value(), numerator, wide);
            acb_mul_2exp_si(w.value(), w.value(), -10);
            acb_mul_arb(z.value(), w.value(), k.radius.value(), wide);
            acb_add(z.value(), z.value(), k.center.value(), wide);
            acb_get_mid(z.value(), z.value());
            acb_sub(w.value(), z.value(), k.center.value(), wide);
            acb_div_arb(w.value(), w.value(), k.radius.value(), wide);
            acb_poly_evaluate(source.value(), input.value(), z.value(), wide);
            acb_poly_evaluate(value.value(), model.polynomial.value(), w.value(), wide);
            acb_get_mid(midpoint.value(), value.value());
            d::RealBall bound = d::root_model_error(model, z.value(), wide), real_radius, imag_radius, residual;
            arb_get_rad_arb(real_radius.value(), acb_realref(value.value()));
            arb_get_rad_arb(imag_radius.value(), acb_imagref(value.value()));
            arb_add(bound.value(), bound.value(), real_radius.value(), wide);
            arb_add(bound.value(), bound.value(), imag_radius.value(), wide);
            acb_pow_si(monomial.value(), z.value(), k.divisor, wide);
            acb_div(difference.value(), source.value(), monomial.value(), wide);
            acb_mul_2exp_si(difference.value(), difference.value(), -k.scale);
            acb_sub(difference.value(), difference.value(), midpoint.value(), wide);
            acb_get_abs_ubound_arf(upper.value(), difference.value(), wide);
            arb_set_arf(residual.value(), upper.value());
            require(arb_le(residual.value(), bound.value()), "the input lies outside the error bound of a model with the goal's rows");
        }
}

void the_rule_on_models() {
    d::ComplexPolynomial input;
    d::ComplexBall c;
    for (slong j = 0; j <= degree; ++j) {
        slong re, im;
        coefficient(re, im, j);
        acb_set_si_si(c.value(), re, im);
        acb_poly_set_coeff_acb(input.value(), j, c.value());
    }
    const d::CoefficientEnvelope envelope(input.value());
    size_t counted = 0, uncounted = 0;
    const auto off = models(input, false, goal_bits, &uncounted);
    const auto on = models(input, true, goal_bits, &counted);
    const auto no_goal = models(input, true, 0, nullptr);
    // A goal of 200 bits is not within the first rung's reach (its allowance is 2^-32, and a row gains under three
    // bits at 3/4 of the radius: 32 more do not bring the tail there to 2^-216): no model gets a row, and none is
    // counted. (100 bits is within reach on the rings that hold the whole polynomial: whole_solves.)
    size_t far_counted = 1;
    const auto far_goal = models(input, true, 200, &far_counted);
    require(far_goal.size() == off.size() && !far_counted, "a goal beyond the rung's reach was counted as having the goal's rows");
    for (size_t i = 0; i < off.size(); ++i) {
        require(far_goal[i].coefficients.size() == off[i].coefficients.size() && arb_equal(far_goal[i].tail.value(), off[i].tail.value()),
                "a goal beyond the rung's reach got further rows");
        for (size_t t = 0; t < off[i].coefficients.size(); ++t)
            require(acb_equal(far_goal[i].coefficients[t].value(), off[i].coefficients[t].value()), "a goal beyond the rung's reach changed a row");
    }
    require(off.size() == on.size() && off.size() == no_goal.size() && off.size() > 20, "the fixture's models differ in number with the switch");
    require(!uncounted && counted, "the count of models with the goal's rows is not the switch's");
    // The rule's least band: at 602 terms no band of this fixture has the rows, at 601 the bands that hold the whole
    // polynomial have them and no other.
    size_t gated = 1, full_bands = 0;
    const auto too_short = models(input, true, goal_bits, &gated, degree + 2);
    const auto whole_only = models(input, true, goal_bits, &full_bands, degree + 1);
    require(!gated && full_bands, "the rule's least band did not decide the bands it acts on");
    for (size_t i = 0; i < off.size(); ++i) {
        require(too_short[i].coefficients.size() == off[i].coefficients.size() && arb_equal(too_short[i].tail.value(), off[i].tail.value()),
                "a band shorter than the rule's least got further rows");
        const bool whole = off[i].lower == 0 && off[i].upper == degree;
        require(whole_only[i].coefficients.size() == (whole ? on[i] : off[i]).coefficients.size(),
                "the rule's least band did not single out the bands that hold the whole polynomial");
    }
    size_t extended = 0, kept_divisor = 0, lowest = 0;
    for (size_t i = 0; i < on.size(); ++i) {
        const auto &a = off[i], &b = on[i], &n = no_goal[i];
        require(acb_equal(a.center.value(), b.center.value()) && a.divisor == b.divisor && a.lower == b.lower &&
                a.upper == b.upper && a.scale == b.scale, "the switch moved a model's chart, band, divisor or scale");
        // Without a goal: the switch-off model, bit for bit.
        require(n.coefficients.size() == a.coefficients.size() && arb_equal(n.tail.value(), a.tail.value()) &&
                arb_equal(n.error.value(), a.error.value()), "the switch changed a model though no goal was set");
        for (size_t t = 0; t < a.coefficients.size(); ++t)
            require(acb_equal(n.coefficients[t].value(), a.coefficients[t].value()), "the switch changed a coefficient though no goal was set");
        // With a goal: the same rows first.
        require(b.coefficients.size() >= a.coefficients.size(), "the goal's rows removed a row");
        for (size_t t = 0; t < a.coefficients.size(); ++t)
            require(acb_equal(b.coefficients[t].value(), a.coefficients[t].value()), "the goal's rows changed a row the model already had");
        d::RealBall allowance, omitted, reach, slack;
        rule_quantities(allowance, omitted, envelope, b);
        if (b.coefficients.size() == a.coefficients.size()) {
            require(arb_equal(b.tail.value(), a.tail.value()) && arb_equal(b.error.value(), a.error.value()),
                    "a model without further rows has another tail or error");
            if (!a.shift) { ++lowest; continue; }
            ++kept_divisor;
            // No further row: the omitted terms are above the allowance at the three radii (half of it, for the
            // radii's rounding here), or the model's own stop already had the tail within it.
            at_three_quarters(reach, a);
            arb_mul_2exp_si(slack.value(), allowance.value(), -1);
            require(arb_gt(omitted.value(), slack.value()) || arb_le(reach.value(), allowance.value()),
                    "a ring whose omitted terms support the goal got no further row");
            continue;
        }
        ++extended;
        require(a.shift != 0, "a model about the lowest index got further rows");
        require(b.coefficients.size() - a.coefficients.size() <= static_cast<size_t>(margin), "the goal's rows went on past their limit");
        arb_mul_2exp_si(slack.value(), allowance.value(), 1);
        require(arb_le(omitted.value(), slack.value()), "a ring whose omitted terms do not support the goal got further rows");
        // The stop: the tail at 3/4 of the radius within the allowance, and not 2^12 times within it (a row gains
        // two to three bits there; a rule without the 3/4, or toward a goal 16 bits beyond, would be).
        at_three_quarters(reach, b);
        require(arb_le(reach.value(), allowance.value()), "the goal's rows ended before the tail at 3/4 of the radius was within the goal's allowance");
        arb_mul_2exp_si(slack.value(), allowance.value(), -12);
        require(arb_gt(reach.value(), slack.value()), "the goal's rows went on far past the goal's allowance");
        against_the_series_and_the_input(input, b);
    }
    require(extended >= 4 && kept_divisor >= 4 && lowest >= 4,
            "the fixture lacks one of: rings with further rows, rings about another divisor without, rings about the lowest index");
}

void whole_solves() {
    reference::ComplexPolynomial complex_input;
    for (slong j = 0; j <= degree; ++j) {
        slong re, im;
        coefficient(re, im, j);
        complex_input.push_back({reference::Rational(re), reference::Rational(im)});
    }
    const auto input = reference::input(complex_input);
    for (const uint64_t bits : {uint64_t(16), uint64_t(53), uint64_t(100)}) {
        cps_options query;
        query.goal = CPS_ROOT_APPROXIMATION;
        query.bits = bits;
        std::optional<cps_result> off;
        uint64_t finisher_off = 0;
        for (const bool goal_rows : {false, true}) {
            auto config = d::maintained_piecewise_config();
            config.regime_exit = false;
            config.middle_divisor = true;
            config.divisor_goal_rows = goal_rows;
            config.goal_rows_min_terms = 0;
            d::PiecewiseRootStatistics stats;
            auto result = d::solve_piecewise_roots(d::dense(*input.get()), query, stats, config);
            require(result.goal_met && result.roots.size() == static_cast<size_t>(degree), "a whole solve did not certify every root");
            // At 16 bits the model's own allowance, 2^-32, is the goal's: no row is added.
            require((stats.goal_row_models > 0) == (goal_rows && bits > 16), "the switch and the goal did not decide the goal's rows in a whole solve");
            if (!goal_rows) {
                finisher_off = stats.finisher_certificates;
                off.emplace(std::move(result));
                continue;
            }
            for (const auto *pair : {&*off, &result}) {
                const auto &from = *pair, &to = pair == &result ? *off : result;
                for (const auto &r : from.roots) {
                    size_t overlapping = 0;
                    for (const auto &s : to.roots) overlapping += acb_overlaps(r.box.value(), s.box.value()) != 0;
                    require(overlapping >= 1, "the roots with the goal's rows are not those without");
                }
            }
            // At 53 bits most of this fixture's roots lie on rings that hold the whole polynomial: the model brings
            // them to the goal, and the finisher is asked for few.
            if (bits == 53)
                require(finisher_off > static_cast<uint64_t>(degree) / 4 && 2 * stats.finisher_certificates < finisher_off,
                        "the goal's rows did not halve the roots left to the finisher");
        }
    }
}

// The rule's least band as the state applies it: with the recipe's value no band of this fixture (601 terms) has the
// rows at a goal of 53 or 84 bits, where the finisher's binary64 tier is the cheaper; at 85 bits, the first goal
// that the tier is taken not to certify (goal_rows_tier_bits), the state lifts the least band and the rows are back.
void the_least_band_in_a_solve() {
    reference::ComplexPolynomial complex_input;
    for (slong j = 0; j <= degree; ++j) {
        slong re, im;
        coefficient(re, im, j);
        complex_input.push_back({reference::Rational(re), reference::Rational(im)});
    }
    const auto input = reference::input(complex_input);
    for (const uint64_t bits : {uint64_t(53), d::goal_rows_tier_bits, d::goal_rows_tier_bits + 1}) {
        cps_options query;
        query.goal = CPS_ROOT_APPROXIMATION;
        query.bits = bits;
        auto config = d::maintained_piecewise_config();
        config.regime_exit = false;
        config.middle_divisor = true;
        config.divisor_goal_rows = true;
        require(config.goal_rows_min_terms > degree + 1, "the recipe's least band is within the fixture's bands");
        d::PiecewiseRootStatistics stats;
        const auto result = d::solve_piecewise_roots(d::dense(*input.get()), query, stats, config);
        require(result.goal_met && result.roots.size() == static_cast<size_t>(degree), "a whole solve did not certify every root");
        require((stats.goal_row_models > 0) == (bits > d::goal_rows_tier_bits), "the state did not apply the rule's least band by the finisher's tier");
    }
}

// The axis charts (the real-roots route's attempt) with the goal's rows: a real fixture of one size with three
// planted real roots, two of them on the rings about the unit circle that hold the whole polynomial and have the
// rows (31/32 and -33/32) and one outside them (3/2). With the rows on and off the attempt answers, each planted
// root lies in exactly one of its regions, and the regions of one run overlap the other's.
void axis_charts() {
    reference::Polynomial real_input;
    for (slong j = 0; j <= degree; ++j) {
        slong re, im;
        coefficient(re, im, j);
        real_input.push_back(reference::Rational(re ? re : 1));
    }
    const std::vector<reference::Rational> planted{reference::Rational(31) / 32, reference::Rational(-33) / 32,
                                                   reference::Rational(3) / 2};
    for (const auto &root : planted) real_input = reference::multiply(real_input, {-root, 1});
    const auto input = reference::input(real_input);
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = goal_bits;
    std::optional<cps_result> off;
    for (const bool goal_rows : {false, true}) {
        auto config = d::maintained_piecewise_config();
        config.axis_only = true;
        config.axis_rounds = d::heuristics::axis_attempt_rounds;
        config.middle_divisor = true;
        config.divisor_goal_rows = goal_rows;
        config.goal_rows_min_terms = 0;
        d::PiecewiseRootStatistics stats;
        auto result = d::solve_piecewise_roots(d::dense(*input.get()), query, stats, config);
        require(result.goal_met, "the axis charts did not answer the real fixture");
        require((stats.goal_row_models > 0) == goal_rows, "the switch did not decide the goal's rows on the axis charts");
        for (const auto &root : planted) {
            d::Rational exact;
            fmpq_set_str(exact.value(), root.str().c_str(), 10);
            size_t holding = 0;
            for (const auto &r : result.roots) holding += arb_contains_fmpq(acb_realref(r.box.value()), exact.value()) != 0;
            require(holding == 1, "a planted real root is not in exactly one of the axis charts' answers");
        }
        if (!goal_rows) { off.emplace(std::move(result)); continue; }
        require(off->roots.size() == result.roots.size(), "the axis charts answer another number of real roots with the goal's rows");
        for (const auto *pair : {&*off, &result}) {
            const auto &from = *pair, &to = pair == &result ? *off : result;
            for (const auto &r : from.roots) {
                size_t overlapping = 0;
                for (const auto &t : to.roots) overlapping += acb_overlaps(r.box.value(), t.box.value()) != 0;
                require(overlapping >= 1, "the real roots with the goal's rows are not those without");
            }
        }
    }
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        the_rule_on_models();
        whole_solves();
        the_least_band_in_a_solve();
        axis_charts();
        std::cout << "piecewise goal rows: the rule on models, the series and the input, whole solves, the least band, the axis charts passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
