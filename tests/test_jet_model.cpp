// input_jet_model (src/numeric/models/jet_model.hpp): a chart's model made from the polynomial's coefficients at
// one point. Checked against exact rational arithmetic, by another route than the code's (the code runs Horner's
// rule with K + 1 accumulators; the oracle sums C(j, t) a_j c^(j-t) term by term):
// - every coefficient ball of the model holds the exact Taylor coefficient in the chart's coordinate, for exact
//   coefficients and for coefficient balls (the oracle then takes polynomials at the balls' corners);
// - the error is a bound: at exact points w of the unit disc, on the circle and inside, the exact
//   |p(c + r w) / 2^scale - model(w)| is at most E |w|^(K+1), the order the model declares;
// - the error is not far from the truth where the truth is easy to state: for positive coefficients, a positive
//   centre and w = 1 it is within (1 + r/c)^degree of the exact remainder (a bound gone astray by a wrong power
//   or binomial fails here or above);
// - an order at or beyond the degree gives the whole polynomial and a zero error; the fields say what the model is
//   (the whole band, no divisor, the order of the remainder); an inexact centre is refused;
// - and what the model is for: a polynomial of degree 24 with eight roots 2^-22 apart about 1 and sixteen far
//   from them. From one model on a disc of radius 2^-17 the method's own proposals and rectangle certificate
//   (propose_piecewise_candidates, certify_root_model) give eight disjoint rectangles at the 53-bit goal, each
//   with one planted root in it.
#include "certify/chart_certificate.hpp"
#include "certify/source_jet_count.hpp"
#include "reference_math.hpp"
#include "methods/piecewise/piecewise_jet_source.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "numeric/models/jet_model.hpp"
#include <certpolysolve/certpolysolve.hpp>
#include <flint/fmpq.h>
#include <array>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace d = certpolysolve::detail;
using reference::require;

namespace {
// Exact complex rationals, enough for the oracle.
struct Q {
    d::Rational re, im;
};
Q q(slong re, slong im = 0, slong shift = 0) { // (re + i im) 2^shift
    Q x;
    fmpq_set_si(x.re.value(), re, 1);
    fmpq_set_si(x.im.value(), im, 1);
    if (shift >= 0) {
        fmpq_mul_2exp(x.re.value(), x.re.value(), static_cast<ulong>(shift));
        fmpq_mul_2exp(x.im.value(), x.im.value(), static_cast<ulong>(shift));
    } else {
        fmpq_div_2exp(x.re.value(), x.re.value(), static_cast<ulong>(-shift));
        fmpq_div_2exp(x.im.value(), x.im.value(), static_cast<ulong>(-shift));
    }
    return x;
}
Q add(const Q &a, const Q &b) {
    Q x;
    fmpq_add(x.re.value(), a.re.value(), b.re.value());
    fmpq_add(x.im.value(), a.im.value(), b.im.value());
    return x;
}
Q sub(const Q &a, const Q &b) {
    Q x;
    fmpq_sub(x.re.value(), a.re.value(), b.re.value());
    fmpq_sub(x.im.value(), a.im.value(), b.im.value());
    return x;
}
Q mul(const Q &a, const Q &b) {
    Q x;
    d::Rational t;
    fmpq_mul(x.re.value(), a.re.value(), b.re.value());
    fmpq_mul(t.value(), a.im.value(), b.im.value());
    fmpq_sub(x.re.value(), x.re.value(), t.value());
    fmpq_mul(x.im.value(), a.re.value(), b.im.value());
    fmpq_mul(t.value(), a.im.value(), b.re.value());
    fmpq_add(x.im.value(), x.im.value(), t.value());
    return x;
}
Q scaled(const Q &a, slong shift) { return mul(a, q(1, 0, shift)); }
d::Rational norm2(const Q &a) {
    d::Rational x, t;
    fmpq_mul(x.value(), a.re.value(), a.re.value());
    fmpq_mul(t.value(), a.im.value(), a.im.value());
    fmpq_add(x.value(), x.value(), t.value());
    return x;
}
// Exact p(z), term by term.
Q value(const std::vector<Q> &p, const Q &z) {
    Q sum = q(0), power = q(1);
    for (const auto &a : p) {
        sum = add(sum, mul(a, power));
        power = mul(power, z);
    }
    return sum;
}
// The exact Taylor coefficient p^(t)(c) / t! = sum_j C(j, t) a_j c^(j-t).
Q taylor(const std::vector<Q> &p, const Q &c, slong t) {
    Q sum = q(0), power = q(1);
    d::Integer binomial;
    for (size_t j = static_cast<size_t>(t); j < p.size(); ++j) {
        fmpz_bin_uiui(binomial.value(), j, static_cast<ulong>(t));
        Q weight;
        fmpq_set_fmpz(weight.re.value(), binomial.value());
        sum = add(sum, mul(mul(p[j], weight), power));
        power = mul(power, c);
    }
    return sum;
}
void set_exact(acb_t out, const Q &x) {
    // Every number of these fixtures is a dyadic of a few hundred bits: 8,192 bits hold it exactly.
    arb_set_fmpq(acb_realref(out), x.re.value(), 8192);
    arb_set_fmpq(acb_imagref(out), x.im.value(), 8192);
    require(acb_is_exact(out), "the fixture's number is not a dyadic the oracle can hand over exactly");
}
d::ComplexPolynomial polynomial(const std::vector<Q> &p, slong radius_exponent = 0, bool with_radius = false) {
    d::ComplexPolynomial out;
    d::ComplexBall a;
    for (size_t j = 0; j < p.size(); ++j) {
        set_exact(a.value(), p[j]);
        if (with_radius) {
            arb_add_error_2exp_si(acb_realref(a.value()), radius_exponent);
            arb_add_error_2exp_si(acb_imagref(a.value()), radius_exponent);
        }
        acb_poly_set_coeff_acb(out.value(), static_cast<slong>(j), a.value());
    }
    return out;
}
bool holds(const acb_t ball, const Q &x) {
    return arb_contains_fmpq(acb_realref(ball), x.re.value()) && arb_contains_fmpq(acb_imagref(ball), x.im.value());
}
d::Rational exact_error(const d::RootModel &model) {
    require(arb_is_exact(model.error.value()), "the model's error is not an exact bound");
    d::Rational e;
    arf_get_fmpq(e.value(), arb_midref(model.error.value()));
    return e;
}
// A deterministic small integer in [-range, range].
slong draw(uint64_t &state, slong range) {
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<slong>((state >> 33) % static_cast<uint64_t>(2 * range + 1)) - range;
}
// The exact points of the unit disc the remainder is checked at: on the circle (3-4-5 and 5-12-13 triangles and
// the axes) and inside.
std::vector<Q> disc_points() {
    std::vector<Q> points{q(1), q(-1), q(0, 1), q(0, -1), q(1, 1, -1), q(-3, 1, -2), q(1, -1, -4), q(0)};
    for (const auto &[a, b, c] : {std::array<slong, 3>{3, 4, 5}, {-4, 3, 5}, {5, -12, 13}, {-12, -5, 13}}) {
        Q point;
        fmpq_set_si(point.re.value(), a, static_cast<ulong>(c));
        fmpq_set_si(point.im.value(), b, static_cast<ulong>(c));
        points.push_back(point);
    }
    return points;
}

// One polynomial, centre, radius, order and precision against the oracle. `corners`: the coefficients are balls of
// radius 2^radius_exponent, and the oracle's polynomials are the midpoints and two corner choices.
void against_the_oracle(const std::vector<Q> &p, const Q &c, slong radius_log2, slong order, slong precision,
                        bool corners, const std::string &what) {
    const slong degree = static_cast<slong>(p.size()) - 1;
    const slong radius_exponent = -40;
    const auto input = polynomial(p, radius_exponent, corners);
    d::ComplexBall center;
    set_exact(center.value(), c);
    const slong K = std::min(order, degree);
    // The same statement by the two ways of computing the Taylor coefficients: Horner's rule a term at a time, and
    // the piecewise state's jet source (block evaluations of the polynomials p^(k) / k!).
    std::vector<d::RootModel> models;
    models.push_back(d::input_jet_model(input.coefficients(), center.value(), radius_log2, order, precision));
    {
        d::PiecewiseJetSource source(polynomial(p, radius_exponent, corners), precision);
        auto blocked = source.model(center.value(), radius_log2, K);
        require(blocked.has_value(), (what + ": the jet source gave no model").c_str());
        slong columns = 0;
        auto streamed = source.model_once(center.value(), radius_log2, K,
            [&](slong column) { return column == columns++; });
        require(streamed && columns == K + 2 &&
            acb_poly_equal(blocked->polynomial.value(), streamed->polynomial.value()) &&
            arb_equal(blocked->error.value(), streamed->error.value()),
            (what + ": streamed and retained Taylor evaluators differ").c_str());
        require(!source.model_once(center.value(), radius_log2, K, [](slong) { return false; }),
                "an exhausted source-column allowance produced a model");
        models.push_back(std::move(*blocked));
    }
  for (const auto &model : models) {
    const auto fail = [&](const char *message) { return what + ": " + message; };
    require(acb_poly_degree(model.polynomial.value()) <= K && model.lower_index == 0 && model.upper_index == degree &&
            model.divisor_shift == 0 && model.divisor_index() == 0 && model.taylor_error_order == K + 1 &&
            arb_is_zero(model.omitted_band_error.value()) && arb_equal(model.taylor_model_error.value(), model.error.value()),
            fail("the model's fields do not say what it is").c_str());
    require(acb_equal(model.center.value(), center.value()), fail("the centre is not the one given").c_str());
    d::RealBall radius;
    arb_one(radius.value());
    arb_mul_2exp_si(radius.value(), radius.value(), radius_log2);
    require(arb_equal(model.radius.value(), radius.value()), fail("the radius is not the power of two given").c_str());
    const auto E = exact_error(model);
    if (order >= degree) require(fmpq_is_zero(E.value()), fail("an order at the degree leaves a remainder").c_str());
    std::vector<std::vector<Q>> oracles{p};
    if (corners) {
        auto up = p, turned = p;
        for (size_t j = 0; j < p.size(); ++j) {
            up[j] = add(p[j], q(1, 1, radius_exponent));
            turned[j] = add(p[j], q(j % 2 ? 1 : -1, j % 3 ? -1 : 1, radius_exponent));
        }
        oracles.push_back(std::move(up));
        oracles.push_back(std::move(turned));
    }
    for (const auto &exact : oracles) {
        // The coefficients, in the chart's coordinate and the model's scale.
        std::vector<Q> local(static_cast<size_t>(K + 1));
        for (slong t = 0; t <= K; ++t) {
            local[static_cast<size_t>(t)] = scaled(taylor(exact, c, t), t * radius_log2 - model.scale);
            d::ComplexBall coefficient;
            acb_poly_get_coeff_acb(coefficient.value(), model.polynomial.value(), t);
            require(holds(coefficient.value(), local[static_cast<size_t>(t)]),
                    fail("a coefficient ball does not hold the exact Taylor coefficient").c_str());
        }
        // The remainder at exact points of the disc: |p(c + r w) / 2^scale - model(w)|^2 <= E^2 |w|^(2 (K + 1)).
        for (const auto &w : disc_points()) {
            const Q z = add(c, scaled(w, radius_log2));
            const Q remainder = sub(scaled(value(exact, z), -model.scale), value(local, w));
            d::Rational bound, modulus = norm2(w);
            fmpq_mul(bound.value(), E.value(), E.value());
            for (slong k = 0; k <= K; ++k) fmpq_mul(bound.value(), bound.value(), modulus.value());
            const auto size = norm2(remainder);
            require(fmpq_cmp(size.value(), bound.value()) <= 0,
                    fail("the exact remainder is above the model's error at a point of the disc").c_str());
        }
    }
  }
}

void random_polynomials() {
    uint64_t state = 20261122;
    size_t cases = 0;
    for (const slong degree : {1, 2, 3, 7, 12, 25, 40})
        for (const slong radius_log2 : {-1, -4, -13, 2})
            for (const slong order : {slong(1), slong(2), slong(5), degree, degree + 3})
                for (const slong precision : {64, 128, 200}) {
                    std::vector<Q> p(static_cast<size_t>(degree + 1));
                    for (auto &a : p) a = q(draw(state, 1000), draw(state, 1000), draw(state, 6));
                    if (fmpq_is_zero(p.back().re.value()) && fmpq_is_zero(p.back().im.value())) p.back() = q(1);
                    const Q c = q(draw(state, 40), draw(state, 40), -4 - draw(state, 2));
                    against_the_oracle(p, c, radius_log2, order, precision, cases % 3 == 1,
                                       "degree " + std::to_string(degree) + ", radius 2^" + std::to_string(radius_log2) +
                                           ", order " + std::to_string(order) + ", " + std::to_string(precision) + " bits");
                    ++cases;
                }
    require(cases == 7 * 4 * 5 * 3, "not every case ran");
}

// Positive coefficients, a positive centre, w = 1: every term of the exact remainder is positive, and the bound
// exceeds it by at most ((c + r) / c)^(j-K-1) a term (the bound puts every omitted order at the first one's power of
// c + r). With r <= c / 8 and degree 40 that is below e^5 < 150.
void not_far_from_the_truth() {
    uint64_t state = 7;
    for (const slong order : {1, 3, 8, 20}) {
        const slong degree = 40, radius_log2 = -5;
        std::vector<Q> p(static_cast<size_t>(degree + 1));
        for (auto &a : p) a = q(1 + (draw(state, 500) + 500), 0, 0);
        const Q c = q(3, 0, -2); // 3/4; r = 1/32 <= c / 8
        const auto input = polynomial(p);
        d::ComplexBall center;
        set_exact(center.value(), c);
        const auto model = d::input_jet_model(input.coefficients(), center.value(), radius_log2, order, 256);
        std::vector<Q> local(static_cast<size_t>(order + 1));
        for (slong t = 0; t <= order; ++t)
            local[static_cast<size_t>(t)] = scaled(taylor(p, c, t), t * radius_log2 - model.scale);
        const Q remainder = sub(scaled(value(p, add(c, q(1, 0, radius_log2))), -model.scale), value(local, q(1)));
        require(fmpq_is_zero(remainder.im.value()) && fmpq_sgn(remainder.re.value()) > 0, "the fixture's remainder is not positive");
        d::Rational limit;
        fmpq_set_si(limit.value(), 150, 1);
        fmpq_mul(limit.value(), limit.value(), remainder.re.value());
        const auto E = exact_error(model);
        require(fmpq_cmp(E.value(), remainder.re.value()) >= 0 && fmpq_cmp(E.value(), limit.value()) <= 0,
                "the error bound is below the exact remainder or more than 150 times above it");
        // The scale brings the largest coefficient near one.
        d::Magnitude largest, size;
        for (slong t = 0; t <= order; ++t) {
            acb_get_mag(size.value(), model.polynomial.value()->coeffs + t);
            if (mag_cmp(size.value(), largest.value()) > 0) mag_set(largest.value(), size.value());
        }
        const double log2_largest = mag_get_d_log2_approx(largest.value());
        require(log2_largest <= 0.01 && log2_largest >= -1.01, "the model's largest coefficient is not near one");
    }
}

void refusals() {
    const auto input = polynomial({q(1), q(2), q(3)});
    d::ComplexBall center;
    acb_set_d(center.value(), 0.5);
    arb_add_error_2exp_si(acb_realref(center.value()), -30);
    bool refused = false;
    try { (void)d::input_jet_model(input.coefficients(), center.value(), -3, 1, 128); }
    catch (const std::invalid_argument &) { refused = true; }
    require(refused, "an inexact centre was not refused");
    acb_set_d(center.value(), 0.5);
    refused = false;
    try { (void)d::input_jet_model(input.coefficients(), center.value(), -3, 0, 128); }
    catch (const std::invalid_argument &) { refused = true; }
    require(refused, "an order of zero was not refused");
}

// Eight roots 1 + g 2^-22, g the eight Gaussian integers of modulus 1 and sqrt 2, and sixteen Gaussian integers at
// distance one or more from 1. One model on the disc of radius 2^-17 about 1; the method's proposals and
// certificates on it.
void a_planted_cluster() {
    std::vector<Q> planted;
    for (const auto &[x, y] : {std::pair<slong, slong>{1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {-1, -1}, {1, -1}, {-1, 1}})
        planted.push_back(add(q(1), q(x, y, -22)));
    std::vector<Q> roots = planted;
    for (const auto &[x, y] : {std::pair<slong, slong>{3, 0}, {-2, 0}, {0, 3}, {0, -3}, {2, 2}, {-2, -2}, {3, -2}, {-2, 3},
                                {4, 1}, {-3, 1}, {1, 4}, {1, -4}, {3, 3}, {-3, -3}, {4, -3}, {-3, 4}})
        roots.push_back(q(x, y));
    std::vector<Q> p{q(1)};
    for (const auto &root : roots) { // p <- p (z - root)
        std::vector<Q> next(p.size() + 1, q(0));
        for (size_t j = 0; j < p.size(); ++j) {
            next[j + 1] = add(next[j + 1], p[j]);
            next[j] = sub(next[j], mul(p[j], root));
        }
        p = std::move(next);
    }
    const slong precision = 512, order = 16, radius_log2 = -17;
    const auto input = polynomial(p);
    d::ComplexBall center;
    acb_one(center.value());
    const auto model = d::input_jet_model(input.coefficients(), center.value(), radius_log2, order, precision);
    cps_options options;
    options.bits = 53;
    options.goal = CPS_ROOT_APPROXIMATION;
    d::PiecewiseRootStatistics stats;
    const auto config = d::maintained_piecewise_config();
    d::RootVector points(acb_poly_degree(model.polynomial.value()));
    const slong proposed = d::propose_piecewise_candidates(points, model, options, precision, stats, config);
    std::vector<bool> found(planted.size(), false);
    std::vector<d::Root> rectangles;
    for (slong i = 0; i < proposed; ++i) {
        d::Root root;
        if (!d::certify_root_model(root, model, points[i], options, precision)) continue;
        require(root.count == 1, "a rectangle of the planted cluster holds more than one root");
        size_t inside = 0;
        d::ComplexBall exact;
        for (size_t k = 0; k < planted.size(); ++k) {
            set_exact(exact.value(), planted[k]);
            if (acb_contains(root.box.value(), exact.value())) {
                ++inside;
                found[k] = true;
            }
        }
        require(inside == 1, "a certified rectangle does not hold exactly one planted root");
        rectangles.push_back(std::move(root));
    }
    for (size_t k = 0; k < planted.size(); ++k)
        require(found[k], "a planted root of the cluster has no certified rectangle");
    // Rectangles of different roots are disjoint (those of one root may repeat).
    d::ComplexBall first, second;
    for (size_t a = 0; a < rectangles.size(); ++a)
        for (size_t b = a + 1; b < rectangles.size(); ++b) {
            size_t ka = planted.size(), kb = planted.size();
            for (size_t k = 0; k < planted.size(); ++k) {
                set_exact(first.value(), planted[k]);
                if (acb_contains(rectangles[a].box.value(), first.value())) ka = k;
                if (acb_contains(rectangles[b].box.value(), first.value())) kb = k;
            }
            require(ka == kb || !acb_overlaps(rectangles[a].box.value(), rectangles[b].box.value()),
                    "rectangles of two planted roots share a point");
        }
}

// A model with the given exact roots (leading coefficient one), coefficient balls of radius 2^radius_exponent and an
// error of 2^error_exponent: what innermost_group reads.
d::RootModel model_of(const std::vector<Q> &roots, slong radius_exponent, slong error_exponent) {
    std::vector<Q> p{q(1)};
    for (const auto &root : roots) {
        std::vector<Q> next(p.size() + 1, q(0));
        for (size_t j = 0; j < p.size(); ++j) {
            next[j + 1] = add(next[j + 1], p[j]);
            next[j] = sub(next[j], mul(p[j], root));
        }
        p = std::move(next);
    }
    d::RootModel model;
    model.polynomial = polynomial(p, radius_exponent, true);
    arb_one(model.radius.value());
    arb_one(model.error.value());
    arb_mul_2exp_si(model.error.value(), model.error.value(), error_exponent);
    return model;
}

// Three roots about 2^-7 of the disc's radius, two about a half, one outside: the sizes of the coefficients say so.
void the_innermost_group() {
    const std::vector<Q> inner{q(5, 0, -9), q(-6, 0, -9), q(0, -11, -10)};              // 0.0098, -0.0117, -0.0107i
    std::vector<Q> roots = inner;
    for (const auto &outer : {q(1, 0, -1), q(-5, 0, -3), q(30)}) roots.push_back(outer); // 0.5, -0.625, 30
    const auto model = model_of(roots, -400, -300);
    const auto group = d::innermost_group(model, 3.0);
    require(group && group->count == 3 && group->resolved && !group->order_limited,
            "the three roots nearest the centre are not seen as the innermost group");
    require(group->radius_log2 < -5.4 && group->radius_log2 > -7.6 && group->gap_log2 > 4.0 && group->gap_log2 < 7.0,
            "the innermost group's radius or its gap is not within a bit and a half of the roots' moduli");
    // Its centre: the three roots' mean, which the outer roots move by about (radius^2 / their distance), here
    // under a twentieth of the group's radius.
    const auto centre = d::group_centre(model, 3, 256);
    require(centre.has_value(), "the group has no centre");
    Q mean = q(0);
    for (const auto &root : inner) mean = add(mean, root);
    d::ComplexBall exact, difference;
    set_exact(exact.value(), mean);
    acb_div_si(exact.value(), exact.value(), 3, 256);
    acb_sub(difference.value(), centre->value(), exact.value(), 256);
    d::Magnitude off;
    acb_get_mag(off.value(), difference.value());
    require(mag_get_d_log2_approx(off.value()) < -6.5 - 4.3, "the group's centre is not near the mean of its roots");
    // A gap that no group has inside the disc: the five inner roots are within 2^5.6 of the root outside, which is
    // not in the disc, so nothing stands apart by 2^7.
    require(!d::innermost_group(model, 7.0), "a group was reported though none stands apart by the gap asked for");
    // Coefficients known to less than a bit: the group is reported as unresolved, not trusted.
    const auto blurred = d::innermost_group(model_of(roots, -8, -300), 3.0);
    require(!blurred || !blurred->resolved, "a group read from coefficients that are not known was called resolved");
    // An error as large as the coefficients beyond the group: the order is too low to say what lies outside it.
    const auto short_model = d::innermost_group(model_of(inner, -400, -2), 3.0);
    require(short_model && short_model->count == 3 && short_model->order_limited,
            "a gap that rests on the model's error alone was not marked");
    require(!d::group_centre(model, 0, 256) && !d::group_centre(model, 7, 256), "a centre was given for no group");
    // What to do next (next_jet). The group above is small in its disc (2^-6.5) and off the centre by a third of its
    // radius: another disc, at its centre, eight times its radius rounded up to a power of two (2^(-6 + 3) of this one).
    const auto move = d::next_jet(model, 256, 3.0, -5.0, 3, true);
    require(move.advice == d::JetAdvice::Move && move.group && move.group->count == 3 && move.offset &&
            move.radius_change == -3, "a small group off its disc's centre is not moved to and sized");
    // Four roots an eighth of the disc from its centre, about it: the model is used.
    const auto use = d::next_jet(model_of({q(1, 0, -3), q(-1, 0, -3), q(0, 1, -3), q(0, -1, -3), q(5), q(0, 7)}, -400, -300),
                                 256, 2.0, -5.0, 3, true);
    require(use.advice == d::JetAdvice::Use && use.group && use.group->count == 4 && !use.offset,
            "a group about the centre that fills an eighth of its disc is not used as it is");
    require(d::next_jet(model_of(roots, -8, -300), 256, 3.0, -5.0, 3, true).advice != d::JetAdvice::Use ||
            !d::innermost_group(model_of(roots, -8, -300), 3.0), "coefficients that are not known do not ask for more bits");
    require(d::next_jet(model_of(inner, -400, -2), 256, 3.0, -5.0, 3, true).advice == d::JetAdvice::HigherOrder &&
            d::next_jet(model_of(inner, -400, -2), 256, 3.0, -5.0, 3, false).advice != d::JetAdvice::HigherOrder,
            "a gap that rests on the model's error does not ask for a higher order where one can be had");
}
void counted_source_disk() {
    constexpr slong p = 160;
    d::RootModel m;
    m.input_jet = true;
    arb_one(m.radius.value());
    d::RealBall one;
    arb_one(one.value());
    // Four actual roots at 1/8. A nonconstant perturbation with this uniform
    // allowance still has four inside one by Rouché on the boundary.
    d::ComplexPolynomial linear;
    d::ComplexBall centre, coefficient;
    acb_set_d(centre.value(), 0.125);
    acb_neg(coefficient.value(), centre.value());
    acb_poly_set_coeff_acb(linear.value(), 0, coefficient.value());
    acb_poly_set_coeff_si(linear.value(), 1, 1);
    acb_poly_pow_ui(m.polynomial.value(), linear.value(), 4, p);
    arb_one(m.error.value());
    arb_mul_2exp_si(m.error.value(), m.error.value(), -8);
    require(d::count_source_jet(m, one, p).count == 4, "uniform source perturbation lost a strict count four");
    uint64_t evaluations = 0;
    const auto proposal = d::group_derivative_centre(m, 4, one, 6, p, evaluations);
    require(proposal && acb_equal(proposal->value(), centre.value()), "degree-four factor mean is not its derivative proposal");
    m.input_jet = false;
    require(d::count_source_jet(m, one, p).count < 0, "non-source chart consumed by the source counter");
    m.input_jet = true;
    acb_poly_zero(m.polynomial.value());
    acb_poly_set_coeff_si(m.polynomial.value(), 1, 1);
    arb_one(m.error.value()); // z + delta permits a zero at 1 with delta = −1.
    require(d::count_source_jet(m, one, p).count < 0, "midpoint-only count under a boundary-sized uncertainty");
    arb_zero(m.error.value());
    acb_poly_set_coeff_si(m.polynomial.value(), 0, -1);
    require(d::count_source_jet(m, one, p).count < 0, "a true boundary zero got a strict certificate");
    require(!d::group_derivative_centre(m, 1, one, 6, p, evaluations), "derivative proposal escaped the parent");
    require(!d::group_derivative_centre(m, 3, one, 6, p, evaluations), "derivative beyond the model degree");
}

void counted_translated_source() {
    constexpr slong bits = 160;
    d::ComplexPolynomial polynomial;
    d::ComplexBall old_center, center, cubic;
    acb_poly_set_coeff_si(polynomial.value(), 2, 1);
    acb_set_d(cubic.value(), 0.0625);
    acb_poly_set_coeff_acb(polynomial.value(), 3, cubic.value());
    // P(z)=z²(1+z/16), so the nonzero cubic tail has its triple zero at the old center.
    auto model = d::input_jet_model(polynomial.coefficients(), old_center.value(), 0, 2, bits);
    acb_set_d(center.value(), 0.25);
    d::SearchStatistics statistics{};
    d::CountContext meter(statistics);
    auto translated = d::TranslatedSourceJet::make(model, center, bits, meter);
    require(translated && meter.metered > 0 && statistics.taylor_shifts == 1, "unmetered source translation");
    for (auto [exponent, expected] : {std::pair(-1, 2), std::pair(-3, 0), std::pair(-2, -1), std::pair(0, -1)}) {
        d::RealBall radius;
        arb_one(radius.value());
        arb_mul_2exp_si(radius.value(), radius.value(), exponent);
        require(translated->count(radius, meter).count == expected, "lost a shifted disk count or accepted its boundary");
    }
    require(statistics.disk_tests == 3 && statistics.graeffe_steps > 0, "child count bypassed the native meter");
    d::CountContext blocked(statistics);
    blocked.allowance = 0;
    require(!d::TranslatedSourceJet::make(model, center, bits, blocked) && blocked.metered == 0,
            "unfunded source translation ran");
    cps_options options;
    options.cancel = [](void *) { return 1; };
    d::CountContext cancelled(statistics);
    cancelled.cancellation = &options;
    d::RealBall half;
    arb_set_d(half.value(), 0.5);
    require(!d::TranslatedSourceJet::make(model, center, bits, cancelled) &&
                translated->count(half, cancelled).count < 0 && cancelled.metered == 0,
            "cancelled source count or translation spent arithmetic work");
    arb_one(model.omitted_band_error.value());
    require(!d::TranslatedSourceJet::make(model, center, bits, meter), "band tail was reused as a centered Taylor tail");
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        random_polynomials();
        not_far_from_the_truth();
        refusals();
        a_planted_cluster();
        the_innermost_group();
        counted_source_disk();
        counted_translated_source();
        std::cout << "jet model: 420 cases against exact arithmetic, the bound's tightness, the refusals, a planted cluster, the innermost group passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
