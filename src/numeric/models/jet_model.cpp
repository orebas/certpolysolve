// input_jet_model (jet_model.hpp): a chart's model made from the polynomial's own coefficients at one point.
// State: none. Called by the piecewise state's cluster jets (piecewise_clusters.cpp) and by the study's lab tool.
#include "numeric/models/jet_model.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace certpolysolve::detail {
namespace {
// A ball computed from exact operands holds the exact result; its midpoint is then within the sum of its two
// radii of that result. The radii go to the disc error and the ball becomes its midpoint
// (DiskPolynomialEvaluator::recenter).
void recenter(acb_t value, mag_t error) {
    Magnitude local;
    mag_add(local.value(), arb_radref(acb_realref(value)), arb_radref(acb_imagref(value)));
    mag_add(error, error, local.value());
    acb_get_mid(value, value);
}
} // namespace

RootModel jet_model_from_taylor(ConstComplexBallView coefficients, const acb_t center, slong radius_log2,
                                std::vector<ComplexBall> taylor) {
    const slong degree = coefficients.size() - 1;
    const slong K = static_cast<slong>(taylor.size()) - 1;
    if (degree < 1 || K < 1 || K > degree || !acb_is_exact(center) || !acb_is_finite(center))
        throw std::invalid_argument("a jet model needs a polynomial of positive degree, an order from one to the "
                                    "degree and an exact finite centre");
    // The chart's coordinate, z = c + 2^radius_log2 w: coefficient t times 2^(t radius_log2), exactly (a ball's
    // midpoint and radius both). Then one power of two for all, so that the largest is near one (the proposals
    // read the coefficients as binary64).
    Magnitude size, largest;
    for (slong t = 0; t <= K; ++t) {
        const auto k = static_cast<size_t>(t);
        acb_mul_2exp_si(taylor[k].value(), taylor[k].value(), t * radius_log2);
        acb_get_mag(size.value(), taylor[k].value());
        if (mag_cmp(size.value(), largest.value()) > 0) mag_set(largest.value(), size.value());
    }
    slong scale = 0;
    if (!mag_is_zero(largest.value()) && mag_is_finite(largest.value())) {
        const double log2_largest = mag_get_d_log2_approx(largest.value());
        if (std::isfinite(log2_largest) && std::fabs(log2_largest) < 4e18)
            scale = static_cast<slong>(std::ceil(log2_largest));
    }
    RootModel model;
    acb_set(model.center.value(), center);
    arb_one(model.radius.value());
    arb_mul_2exp_si(model.radius.value(), model.radius.value(), radius_log2);
    model.lower_index = 0;
    model.upper_index = degree;
    model.divisor_shift = 0;
    model.scale = scale;
    acb_poly_fit_length(model.polynomial.value(), K + 1);
    for (slong t = 0; t <= K; ++t) {
        const auto k = static_cast<size_t>(t);
        acb_mul_2exp_si(taylor[k].value(), taylor[k].value(), -scale);
        acb_poly_set_coeff_acb(model.polynomial.value(), t, taylor[k].value());
    }
    // The remainder. For |h| <= r, Taylor's formula with the integral remainder gives
    //     |p(c + h) - sum_{t <= K} p^(t)(c) h^t / t!| <= |h|^(K+1) max_{0 <= s <= 1} |p^(K+1)(c + s h)| / (K+1)!,
    // and p^(K+1)(z) / (K+1)! = sum_{j > K} C(j, K+1) a_j z^(j-K-1), at most sum_{j > K} C(j, K+1) |a_j| rho^(j-K-1)
    // for |z| <= rho = |c| + r. The binomials by C(j, m) = C(j-1, m) j / (j - m), the powers of rho by a product:
    // every operation an upper bound of an upper bound.
    const slong m = K + 1;
    Magnitude norm, rho, radius, power, binomial, term, sum;
    acb_get_mag(norm.value(), center);
    mag_set_ui_2exp_si(radius.value(), 1, radius_log2);
    mag_add(rho.value(), norm.value(), radius.value());
    mag_one(power.value());
    mag_one(binomial.value());
    for (slong j = m; j <= degree; ++j) {
        if (j > m) {
            mag_mul(power.value(), power.value(), rho.value());
            mag_mul_ui(binomial.value(), binomial.value(), static_cast<ulong>(j));
            mag_div_ui(binomial.value(), binomial.value(), static_cast<ulong>(j - m));
        }
        acb_get_mag(size.value(), coefficients[j]);
        mag_mul(term.value(), size.value(), power.value());
        mag_mul(term.value(), term.value(), binomial.value());
        mag_add(sum.value(), sum.value(), term.value());
    }
    mag_mul_2exp_si(sum.value(), sum.value(), m * radius_log2 - scale);
    arb_zero(model.error.value());
    arf_set_mag(arb_midref(model.error.value()), sum.value());
    // The whole polynomial is in the model: no band is omitted, and the error is the Taylor remainder alone, which
    // vanishes to order K + 1 at the centre (root_model_error's local bound).
    arb_zero(model.omitted_band_error.value());
    model.taylor_model_error = model.error;
    model.taylor_error_order = m;
    model.input_jet = true;
    return model;
}

RootModel input_jet_model(ConstComplexBallView coefficients, const acb_t center, slong radius_log2, slong order,
                          slong precision) {
    const slong degree = coefficients.size() - 1;
    if (degree < 1 || order < 1 || precision < 2 || !acb_is_exact(center) || !acb_is_finite(center))
        throw std::invalid_argument("a jet model needs a polynomial of positive degree, a positive order and an "
                                    "exact finite centre");
    const slong K = std::min(order, degree);
    // The jet. With h_k[j] accumulator k after the coefficients of index j and above,
    //     h_k[j] = h_k[j + 1] c + h_(k-1)[j + 1],   h_0[j] = h_0[j + 1] c + a_j,   h_k[degree + 1] = 0,
    // and h_k[0] = p^(k)(c) / k! (the synthetic divisions by z - c, all at once). Each accumulator is kept as an
    // exact midpoint m_k and a radius e_k with |h_k - m_k| <= e_k. One step computes the ball m_k c + m_(k-1) from
    // exact operands (c is exact), so the ball holds that number and its new midpoint m_k' is within the ball's
    // radii of it; then
    //     |h_k c + h_(k-1) - m_k'| <= e_k |c| + e_(k-1) + (the ball's radii),
    // with e_(k-1) the radius before this step: k runs downward, as the values do. For k = 0 the coefficient's own
    // ball enters the sum, and its radius with it. Radii are magnitudes, rounded up in every operation, and |c| is
    // an upper bound of the modulus: no rectangle is rotated, which is what makes Horner's rule in complex balls
    // lose a factor |Re c| + |Im c| a step.
    std::vector<ComplexBall> jet(static_cast<size_t>(K + 1));
    std::vector<Magnitude> error(static_cast<size_t>(K + 1));
    Magnitude norm;
    acb_get_mag(norm.value(), center);
    for (slong j = degree; j >= 0; --j) {
        for (size_t k = static_cast<size_t>(K); k > 0; --k) {
            acb_mul(jet[k].value(), jet[k].value(), center, precision);
            acb_add(jet[k].value(), jet[k].value(), jet[k - 1].value(), precision);
            mag_mul(error[k].value(), error[k].value(), norm.value());
            mag_add(error[k].value(), error[k].value(), error[k - 1].value());
            recenter(jet[k].value(), error[k].value());
        }
        acb_mul(jet[0].value(), jet[0].value(), center, precision);
        acb_add(jet[0].value(), jet[0].value(), coefficients[j], precision);
        mag_mul(error[0].value(), error[0].value(), norm.value());
        recenter(jet[0].value(), error[0].value());
    }
    // Each midpoint with its disc radius is a ball that holds p^(k)(c) / k!.
    for (size_t k = 0; k <= static_cast<size_t>(K); ++k) acb_add_error_mag(jet[k].value(), error[k].value());
    return jet_model_from_taylor(coefficients, center, radius_log2, std::move(jet));
}

std::optional<JetGroup> innermost_group(const RootModel &model, double least_gap_log2) {
    const slong K = acb_poly_degree(model.polynomial.value());
    if (K < 1) return std::nullopt;
    // log2 of each coefficient's size (its midpoint's; a ball about zero counts by its radius, and is unresolved),
    // and the model's error as the coefficient of order K + 1.
    std::vector<double> size(static_cast<size_t>(K + 2), -std::numeric_limits<double>::infinity());
    std::vector<bool> known(static_cast<size_t>(K + 2), false);
    Magnitude upper, radius, lower;
    Float bound;
    for (slong t = 0; t <= K; ++t) {
        const acb_srcptr a = model.polynomial.value()->coeffs + t;
        acb_get_mag(upper.value(), a);
        if (mag_is_zero(upper.value()) || !mag_is_finite(upper.value())) continue;
        size[static_cast<size_t>(t)] = mag_get_d_log2_approx(upper.value());
        mag_add(radius.value(), arb_radref(acb_realref(a)), arb_radref(acb_imagref(a)));
        acb_get_mag_lower(lower.value(), a);
        mag_mul_2exp_si(lower.value(), lower.value(), -1);
        known[static_cast<size_t>(t)] = mag_cmp(radius.value(), lower.value()) <= 0;
    }
    arb_get_mag(upper.value(), model.error.value());
    if (!mag_is_zero(upper.value()) && mag_is_finite(upper.value()))
        size[static_cast<size_t>(K + 1)] = mag_get_d_log2_approx(upper.value());
    // The upper hull of (t, size[t]), t = 0 .. K + 1, by a monotone chain.
    std::vector<slong> hull;
    const auto above = [&](slong a, slong b, slong c) { // b lies on or below the chord from a to c
        return (size[static_cast<size_t>(b)] - size[static_cast<size_t>(a)]) * static_cast<double>(c - a) <=
               (size[static_cast<size_t>(c)] - size[static_cast<size_t>(a)]) * static_cast<double>(b - a);
    };
    for (slong t = 0; t <= K + 1; ++t) {
        if (!std::isfinite(size[static_cast<size_t>(t)])) continue;
        while (hull.size() >= 2 && above(hull[hull.size() - 2], hull.back(), t)) hull.pop_back();
        hull.push_back(t);
    }
    // Edge i runs from hull[i] to hull[i + 1]; its roots have log2 modulus -(slope).
    const auto modulus = [&](size_t i) {
        return -(size[static_cast<size_t>(hull[i + 1])] - size[static_cast<size_t>(hull[i])]) /
               static_cast<double>(hull[i + 1] - hull[i]);
    };
    for (size_t i = 0; i + 1 < hull.size(); ++i) {
        const slong k = hull[i + 1];
        if (k > K) break;                    // the error's own point: no vertex of the polynomial
        const double inner = modulus(i);
        if (inner > 0) break;                // these roots are outside the disc, and so is every later group
        const bool last = i + 2 >= hull.size();
        const double gap = last ? std::numeric_limits<double>::infinity() : modulus(i + 1) - inner;
        if (gap < least_gap_log2) continue;
        JetGroup group;
        group.count = k;
        group.radius_log2 = inner;
        group.gap_log2 = gap;
        group.resolved = true;
        for (size_t j = 0; j <= i + 1; ++j) group.resolved = group.resolved && known[static_cast<size_t>(hull[j])];
        // The next vertex decides the gap: the error's point there, or an unresolved coefficient, leaves it open.
        if (!last) {
            const slong next = hull[i + 2];
            group.order_limited = next > K;
            group.resolved = group.resolved && (next > K || known[static_cast<size_t>(next)]);
        }
        return group;
    }
    return std::nullopt;
}

std::optional<ComplexBall> group_centre(const RootModel &model, slong count, slong precision) {
    const slong K = acb_poly_degree(model.polynomial.value());
    if (count < 1 || count > K) return std::nullopt;
    const acb_srcptr a = model.polynomial.value()->coeffs;
    if (acb_contains_zero(a + count)) return std::nullopt;
    ComplexBall centre;
    acb_div(centre.value(), a + (count - 1), a + count, precision);
    acb_div_si(centre.value(), centre.value(), count, precision);
    acb_neg(centre.value(), centre.value());
    if (!acb_is_finite(centre.value())) return std::nullopt;
    return centre;
}

std::optional<ComplexBall> group_derivative_centre(const RootModel &model, slong count, const RealBall &fraction,
                                                  unsigned max_steps, slong precision, uint64_t &evaluations) {
    if (!max_steps || precision < 2 || !arb_is_positive(fraction.value())) return {};
    auto centre = group_centre(model, count, precision);
    if (!centre) return {};
    RealBall modulus;
    acb_get_mid(centre->value(), centre->value());
    acb_abs(modulus.value(), centre->value(), precision);
    if (!arb_lt(modulus.value(), fraction.value())) return {};
    ComplexPolynomial derivative;
    acb_poly_nth_derivative(derivative.value(), model.polynomial.value(), static_cast<ulong>(count - 1), precision);
    Magnitude last, size;
    mag_inf(last.value());
    for (unsigned step = 1; step < max_steps; ++step) {
        ComplexBall value, slope, correction, next;
        acb_poly_evaluate2(value.value(), slope.value(), derivative.value(), centre->value(), precision);
        ++evaluations;
        if (acb_contains_zero(slope.value())) return {};
        acb_div(correction.value(), value.value(), slope.value(), precision);
        acb_sub(next.value(), centre->value(), correction.value(), precision);
        acb_get_mid(next.value(), next.value());
        acb_abs(modulus.value(), next.value(), precision);
        if (!arb_lt(modulus.value(), fraction.value())) return {};
        if (acb_equal(next.value(), centre->value())) break;
        *centre = std::move(next);
        acb_get_mag(size.value(), correction.value());
        mag_mul_2exp_si(last.value(), last.value(), -1);
        if (mag_cmp(size.value(), last.value()) >= 0) break;
        mag_set(last.value(), size.value());
    }
    return centre;
}

JetNext next_jet(const RootModel &model, slong precision, double least_gap_log2, double small_log2, slong fill_log2,
                 bool order_can_grow) {
    JetNext next;
    next.group = innermost_group(model, least_gap_log2);
    if (!next.group) return next; // nothing stands apart in the disc: the model is used as it is
    const auto &group = *next.group;
    if (!group.resolved) {
        next.advice = JetAdvice::MoreBits;
        return next;
    }
    if (group.order_limited && order_can_grow) {
        next.advice = JetAdvice::HigherOrder;
        return next;
    }
    auto offset = group_centre(model, group.count, precision);
    double offset_log2 = -std::numeric_limits<double>::infinity();
    if (offset) {
        Magnitude size;
        acb_get_mag(size.value(), offset->value());
        if (!mag_is_zero(size.value())) offset_log2 = mag_get_d_log2_approx(size.value());
    }
    const bool off_centre = offset && offset_log2 > group.radius_log2 - 2 && offset_log2 < 0;
    const bool small = group.radius_log2 < small_log2;
    if (!off_centre && !small) return next;
    next.advice = JetAdvice::Move;
    if (off_centre) next.offset = std::move(offset);
    next.radius_change = static_cast<slong>(std::ceil(group.radius_log2)) + fill_log2;
    return next;
}
} // namespace certpolysolve::detail
