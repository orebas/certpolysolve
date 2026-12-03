// PiecewiseRootConfig::cluster_search, cluster_places and cluster_owned (piecewise_clusters.cpp; a study, off everywhere): at a round's end, the roots
// the round left are finished on the input itself, each from a model of its own (input_jet_model), where that
// costs less than the next rung. Checked on a fixture with coefficients of one size (degree 600) times four roots
// 2^-24 apart about 3/4 + 5i/8:
// - with the switch off, no model is made from the input and the solve is what it was;
// - with the switch on, the solve certifies every root, takes no more rounds, makes models from the input and
//   takes final certificates from them; its regions are those of the solve without the switch (each overlaps one
//   of the other's and no more than it should), and each planted root, known exactly, lies in exactly one region,
//   which holds one root;
// - at a goal of 100 bits the same roots, and no more rounds;
// - the source finisher's certificate of order 3 (PiecewiseRootConfig::finisher_jet_order) proves a root beside the
//   cluster that its linear certificate refuses at two precisions;
// - the source finisher's smaller rectangle (PiecewiseRootConfig::finisher_smaller_rectangle): the model it is
//   made on, against exact rational arithmetic; the same root proved from the linear certificate's own two
//   evaluations; near the root, never a rectangle without it; and a solve with the switch;
// - the search's resumed runs (PiecewiseRootConfig::search_resume) with the smaller rectangle and the places: the
//   same roots, no more rounds, and with the switch off no point kept or resumed.
#include "exact_winding_api.hpp"
#include "methods/piecewise/finishing/piecewise_finisher_source.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "methods/piecewise/piecewise_search_starts.hpp"
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include <flint/fmpq.h>
#include <array>
#include <iostream>
#include <limits>
#include <vector>

namespace d = certpolysolve::detail;
using reference::require;

namespace {
constexpr slong base_degree = 600;

// The fixture's large factor: small Gaussian integers, never zero at the ends (the goal's rows' fixture).
reference::ComplexPolynomial large_factor() {
    reference::ComplexPolynomial p;
    for (slong j = 0; j <= base_degree; ++j) {
        slong re = j % 7 - 3, im = j % 5 - 2;
        if (j == 0 || j == base_degree) re = 1, im = 0;
        p.push_back({reference::Rational(re), reference::Rational(im)});
    }
    return p;
}
// The planted roots: 3/4 + 5i/8 + g 2^-24, g = 1, -1, i, -i.
std::vector<reference::Complex> planted() {
    const reference::Rational step = reference::Rational(1) / reference::Rational(reference::Integer(1) << 24);
    std::vector<reference::Complex> roots;
    for (const auto &[x, y] : {std::array<int, 2>{1, 0}, {-1, 0}, {0, 1}, {0, -1}})
        roots.push_back({reference::Rational(3, 4) + x * step, reference::Rational(5, 8) + y * step});
    return roots;
}
void set_exact(acb_t out, const reference::Complex &z) {
    d::Rational re, im;
    require(!fmpq_set_str(re.value(), z.real.str().c_str(), 10) && !fmpq_set_str(im.value(), z.imag.str().c_str(), 10),
            "a planted root is not a rational the test can hand over");
    arb_set_fmpq(acb_realref(out), re.value(), 4096);
    arb_set_fmpq(acb_imagref(out), im.value(), 4096);
    require(acb_is_exact(out), "a planted root is not a dyadic");
}

struct Solved {
    cps_result result;
    d::PiecewiseRootStatistics stats;
};
Solved solve(const certpolysolve::Polynomial &input, uint64_t bits, bool cluster_jets, bool smaller_rectangle = false,
             bool places = false, bool resume = false, bool polygon = false) {
    auto config = d::maintained_piecewise_config();
    config.regime_exit = false;
    config.cluster_search = config.cluster_places = config.cluster_owned = cluster_jets;
    config.cluster_places = config.cluster_places || places;
    config.finisher_smaller_rectangle = smaller_rectangle;
    config.search_resume = resume;
    config.search_polygon_starts = polygon;
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = bits;
    Solved solved;
    solved.result = d::solve_piecewise_roots(d::dense(*input.get()), query, solved.stats, config);
    return solved;
}

// Two solves of one input, without a switch and with it: the regions of each are of the other's roots, and each
// root that is known exactly lies in exactly one region of the solve with the switch, which holds one root.
void same_roots(const Solved &off, const Solved &on, const std::vector<reference::Complex> &roots) {
    for (const auto *pair : {&off.result, &on.result}) {
        const auto &from = *pair, &to = pair == &on.result ? off.result : on.result;
        for (const auto &r : from.roots) {
            size_t overlapping = 0;
            for (const auto &s : to.roots) overlapping += acb_overlaps(r.box.value(), s.box.value()) != 0;
            require(overlapping >= 1, "the roots with the switch are not those without");
        }
    }
    // The regions of one solve are disjoint, so a planted root in one of them is in no other.
    d::ComplexBall exact;
    for (const auto &root : roots) {
        set_exact(exact.value(), root);
        size_t holding = 0;
        for (const auto &r : on.result.roots)
            if (acb_contains(r.box.value(), exact.value())) {
                ++holding;
                require(r.count == 1, "a region about a planted root holds more than one root");
            }
        require(holding == 1, "a planted root is not in exactly one region of the solve with the switch");
    }
}

void the_switch(uint64_t bits, bool expect_gain) {
    const auto roots = planted();
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const size_t degree = polynomial.size() - 1;
    const auto input = reference::input(polynomial);
    const auto off = solve(input, bits, false), on = solve(input, bits, true);
    uint64_t counted_off = 0, counted_on = 0;
    for (const auto &r : off.result.roots) counted_off += r.count;
    for (const auto &r : on.result.roots) counted_on += r.count;
    require(off.result.goal_met && counted_off == degree, "the solve without the switch did not certify every root");
    require(off.stats.cluster_calls == 0 && off.stats.cluster_jets == 0 && off.stats.cluster_owned_jets == 0,
            "a model was made from the input with the switches off");
    require(on.result.goal_met && counted_on == degree, "the solve with the switch did not certify every root");
    require(on.stats.rounds <= off.stats.rounds, "the solve with the switch took more rounds");
    std::cout << "cluster jets at " << bits << " bits: rounds " << off.stats.rounds << " to " << on.stats.rounds
              << ", counted work " << d::counted_work(off.stats.work) * 1e-9 << " to " << d::counted_work(on.stats.work) * 1e-9
              << ", calls " << on.stats.cluster_calls << " (" << on.stats.cluster_calls_unfinished << " with a round after), seeds "
              << on.stats.cluster_seeds << ", models at places " << on.stats.cluster_jets << " (roots " << on.stats.cluster_jet_roots
              << "), at owned roots " << on.stats.cluster_owned_jets << " (roots " << on.stats.cluster_owned_roots << ")\n";
    // Where the solve without the switches takes more than one round here, the models are what ends it sooner.
    if (expect_gain)
        require(on.stats.cluster_calls > 0 && on.stats.cluster_jet_roots + on.stats.cluster_owned_roots > 0 &&
                on.stats.rounds < off.stats.rounds,
                "with the switches on no root took its certificate from a model of the input, or no round was spared");
    same_roots(off, on, roots);
}

// PiecewiseRootConfig::finisher_jet_order (PiecewiseFinisherSource::certify). The source finisher's certificate is
// the value and the derivative on a disc of the goal's size with the second derivative's bound, and that bound does
// not know the root: beside a cluster, where the polynomial is far smaller than its terms, it is refused at any
// precision. The fixture's large factor times four roots 2^-24 apart about 3/4 + 5i/8 and one more root 2^-9 from
// them: at that root, given exactly, the linear certificate is refused at 256 bits and at 512, and a certificate of
// order 3 on the same disc proves a rectangle of the goal's width that holds it.
void the_finishers_longer_certificate() {
    auto roots = planted();
    const reference::Complex beside{reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)};
    roots.push_back(beside);
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const auto input = reference::input(polynomial);
    const auto coefficients = d::dense(*input.get()).coefficients;
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 53;
    d::ComplexBall exact;
    set_exact(exact.value(), beside);
    for (const slong bits : {256, 512}) {
        d::PiecewiseRootStatistics stats;
        d::PiecewiseFinisherSource linear(coefficients, stats);
        require(!linear.certify(exact.value(), query, bits).has_value(),
                "the fixture's root beside the cluster is within the linear certificate's reach: the test does not test");
        require(stats.finisher_jet_asked == 0, "a longer certificate was tried with the order at one");
    }
    d::PiecewiseRootStatistics stats;
    d::PiecewiseFinisherSource cubic(coefficients, stats, false, d::PiecewiseFinisherSource::established_preparation_operations, 3);
    auto certificate = cubic.certify(exact.value(), query, 256);
    require(certificate.has_value() && stats.finisher_jet_asked == 1 && stats.finisher_jet_proved == 1,
            "the certificate of order 3 did not prove the root that the linear one refuses");
    const auto &proof = certificate->proof();
    require(proof.count == 1 && acb_contains(proof.box.value(), exact.value()),
            "the longer certificate's rectangle does not hold the root it was made at");
    // The rectangle meets the goal: its width is within 2^-53 of the root's modulus.
    d::Magnitude width, modulus;
    mag_max(width.value(), arb_radref(acb_realref(proof.box.value())), arb_radref(acb_imagref(proof.box.value())));
    acb_get_mag_lower(modulus.value(), proof.box.value());
    mag_mul_2exp_si(modulus.value(), modulus.value(), -53);
    require(mag_cmp(width.value(), modulus.value()) <= 0, "the longer certificate's rectangle is wider than the goal");
    // The other four planted roots are not in it.
    d::ComplexBall other;
    for (const auto &root : planted()) {
        set_exact(other.value(), root);
        require(!acb_contains(proof.box.value(), other.value()), "the rectangle holds a root of the cluster beside it");
    }
}

// An exact dyadic real as a rational of the reference arithmetic.
reference::Rational exact_rational(const arb_t x) {
    require(arb_is_exact(x), "a number the oracle is to read is not exact");
    d::Rational q;
    arf_get_fmpq(q.value(), arb_midref(x));
    char *numerator = fmpz_get_str(nullptr, 10, fmpq_numref(q.value()));
    char *denominator = fmpz_get_str(nullptr, 10, fmpq_denref(q.value()));
    const reference::Rational value = reference::Rational(reference::Integer(std::string(numerator))) /
                                      reference::Rational(reference::Integer(std::string(denominator)));
    flint_free(numerator);
    flint_free(denominator);
    return value;
}
reference::Rational norm2(const reference::Complex &z) { return z.real * z.real + z.imag * z.imag; }
// Whether a ball holds an exact rational point (any rational: no precision is involved).
bool holds(const acb_t ball, const reference::Complex &z) {
    d::Rational re, im;
    require(!fmpq_set_str(re.value(), z.real.str().c_str(), 10) && !fmpq_set_str(im.value(), z.imag.str().c_str(), 10),
            "a rational of the oracle could not be handed over");
    return arb_contains_fmpq(acb_realref(ball), re.value()) && arb_contains_fmpq(acb_imagref(ball), im.value());
}

// PiecewiseFinisherSource::linear_model and smaller_model against exact rational arithmetic, by another route than
// the code's: the polynomial's exact Taylor coefficients t_j at the centre (reference::shifted), so that
// p(c + h) - p(c) - p'(c) h = sum over j >= 2 of t_j h^j exactly. For shrinks k from 0 to 47 and dyadic points w
// of the unit disc, on the circle and inside:
// - the model's two coefficient balls hold p(c) and p'(c) r 2^-k, and its radius is r 2^-k exactly;
// - what the model says of the point c + r 2^-k w, as the certificate reads it (root_model_error at that point,
//   in the input's coordinate), bounds the exact remainder there;
// - with `tight` (positive coefficients at a positive centre, where the coefficient bound of p'' loses nothing)
//   that bound is within twice the exact remainder at w = 1 and at w = 1/4: a remainder said to vanish faster or
//   slower than its square fails one of the two, at any shrink.
void the_smaller_model(const reference::ComplexPolynomial &polynomial, const reference::Complex &centre, bool tight) {
    const auto input = reference::input(polynomial);
    const auto coefficients = d::dense(*input.get()).coefficients;
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 53;
    const slong bits = 192;
    d::PiecewiseRootStatistics stats;
    d::PiecewiseFinisherSource source(coefficients, stats);
    d::ComplexBall c;
    set_exact(c.value(), centre);
    const auto linear = source.linear_model(c.value(), query, bits);
    require(linear.has_value() && acb_equal(linear->center.value(), c.value()), "no linear model at an exact centre");
    const auto taylor = reference::shifted(polynomial, centre);
    require(taylor.size() >= 3, "the fixture has no second derivative");
    const reference::Rational radius = exact_rational(linear->radius.value());
    // w = (a + b i) / 4.
    const std::array<std::array<long, 2>, 8> points{{{4, 0}, {0, 4}, {-4, 0}, {2, 0}, {1, 0}, {2, 2}, {-1, 3}, {3, -2}}};
    d::ComplexBall z;
    for (const slong shrink : {0, 1, 6, 14, 30, 47}) {
        const auto model = d::PiecewiseFinisherSource::smaller_model(*linear, shrink, bits);
        const reference::Rational scaled = radius / reference::Rational(reference::Integer(1) << shrink);
        require(exact_rational(model.radius.value()) == scaled, "the smaller model's radius is not the disc's 2^-shrink");
        require(acb_poly_degree(model.polynomial.value()) == 1 && holds(model.polynomial.value()->coeffs, taylor[0]),
                "the smaller model's value is not the input's");
        require(holds(model.polynomial.value()->coeffs + 1, reference::Complex{scaled, 0} * taylor[1]),
                "the smaller model's linear coefficient is not the derivative times its radius");
        for (const auto &[a, b] : points) {
            const reference::Complex w{reference::Rational(a, 4), reference::Rational(b, 4)};
            require(norm2(w) <= 1, "a test point is outside the unit disc");
            const reference::Complex h = reference::Complex{scaled, 0} * w;
            reference::Complex remainder{0, 0};
            for (size_t j = taylor.size(); j-- > 2;) remainder = remainder * h + taylor[j];
            remainder = remainder * h * h;
            set_exact(z.value(), centre + h);
            const auto said = d::root_model_error(model, z.value(), bits);
            d::Float upper;
            arb_get_ubound_arf(upper.value(), said.value(), bits);
            d::RealBall exact_upper;
            arb_set_arf(exact_upper.value(), upper.value());
            const reference::Rational bound = exact_rational(exact_upper.value());
            require(norm2(remainder) <= bound * bound, "the input is further from the smaller model than the model says");
            if (tight && b == 0 && (a == 4 || a == 1))
                require(bound * bound <= 4 * norm2(remainder), "the smaller model's bound is more than twice the remainder it bounds");
        }
        require(model.taylor_error_order == 2 && arb_is_zero(model.omitted_band_error.value()) &&
                arb_equal(model.error.value(), model.taylor_model_error.value()), "the smaller model does not say what it is");
    }
}

// PiecewiseRootConfig::finisher_smaller_rectangle (PiecewiseFinisherSource::certify_smaller), on the fixture of
// the_finishers_longer_certificate with one root more: the root 2^-9 from four roots 2^-24 apart, which the linear
// certificate refuses at 256 and at 512 bits, and a root 2^-12 from them, whose remainder bound is 2^12 times
// further above its derivative. With the switch the same value and derivative prove a rectangle that holds the
// root, of the goal's width or less, with no other planted root in it, and no longer model is asked for; the
// nearer root's rectangle is smaller than the goal's (the shrink is used). Near the root (the root moved by 2^-e)
// a rectangle is proved or not, and never one without the root; at a point that is no root, none.
void the_finishers_smaller_rectangle() {
    auto roots = planted();
    const reference::Complex beside{reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)};
    const reference::Complex nearer{reference::Rational(3, 4), reference::Rational(5, 8) + reference::Rational(1, 4096)};
    roots.push_back(beside);
    roots.push_back(nearer);
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const auto input = reference::input(polynomial);
    const auto coefficients = d::dense(*input.get()).coefficients;
    cps_options query;
    query.goal = CPS_ROOT_APPROXIMATION;
    query.bits = 53;
    d::ComplexBall exact;
    set_exact(exact.value(), beside);
    const auto established = d::PiecewiseFinisherSource::established_preparation_operations;
    for (const slong bits : {256, 512}) {
        d::PiecewiseRootStatistics stats;
        d::PiecewiseFinisherSource linear(coefficients, stats);
        require(!linear.certify(exact.value(), query, bits).has_value() && stats.finisher_smaller_asked == 0,
                "the fixture's root is within the linear certificate's reach, or a smaller rectangle was tried unasked");
    }
    d::PiecewiseRootStatistics stats;
    d::PiecewiseFinisherSource smaller(coefficients, stats, false, established, 1, true);
    auto certificate = smaller.certify(exact.value(), query, 256);
    require(certificate.has_value() && stats.finisher_smaller_asked == 1 && stats.finisher_smaller_proved == 1 &&
            stats.finisher_jet_asked == 0,
            "the smaller rectangle did not prove the root that the linear certificate refuses");
    const auto &proof = certificate->proof();
    require(proof.count == 1 && acb_contains(proof.box.value(), exact.value()),
            "the smaller rectangle does not hold the root it was made at");
    d::Magnitude width, modulus;
    mag_max(width.value(), arb_radref(acb_realref(proof.box.value())), arb_radref(acb_imagref(proof.box.value())));
    acb_get_mag_lower(modulus.value(), proof.box.value());
    mag_mul_2exp_si(modulus.value(), modulus.value(), -53);
    require(mag_cmp(width.value(), modulus.value()) <= 0, "the smaller rectangle is wider than the goal");
    d::ComplexBall other;
    for (const auto &root : planted()) {
        set_exact(other.value(), root);
        require(!acb_contains(proof.box.value(), other.value()), "the rectangle holds a root of the cluster beside it");
    }
    // The nearer root: refused by the linear certificate, proved on a rectangle a quarter of the goal's or less.
    {
        d::ComplexBall at;
        set_exact(at.value(), nearer);
        d::PiecewiseRootStatistics plain_stats, counts;
        d::PiecewiseFinisherSource plain(coefficients, plain_stats);
        require(!plain.certify(at.value(), query, 256).has_value(), "the nearer root is within the linear certificate's reach");
        d::PiecewiseFinisherSource source(coefficients, counts, false, established, 1, true);
        auto tight = source.certify(at.value(), query, 256);
        require(tight.has_value() && counts.finisher_smaller_proved == 1, "the smaller rectangle did not prove the nearer root");
        const auto &box = tight->proof().box;
        require(tight->proof().count == 1 && acb_contains(box.value(), at.value()), "the nearer root's rectangle does not hold it");
        mag_max(width.value(), arb_radref(acb_realref(box.value())), arb_radref(acb_imagref(box.value())));
        acb_get_mag_lower(modulus.value(), box.value());
        mag_mul_2exp_si(modulus.value(), modulus.value(), -55);
        require(mag_cmp(width.value(), modulus.value()) <= 0, "the nearer root's rectangle is not smaller than the goal's: the shrink is not tested");
        for (const auto &root : roots) {
            if (root.real == nearer.real && root.imag == nearer.imag) continue;
            set_exact(other.value(), root);
            require(!acb_contains(box.value(), other.value()), "the nearer root's rectangle holds another planted root");
        }
    }
    // Near the root.
    size_t proved = 0;
    for (const slong e : {56, 60, 64, 70, 80, 90, 100, 120, 160, 200}) {
        d::ComplexBall near = exact;
        d::RealBall step;
        arb_one(step.value());
        arb_mul_2exp_si(step.value(), step.value(), -e);
        arb_add(acb_realref(near.value()), acb_realref(near.value()), step.value(), 4096);
        arb_sub(acb_imagref(near.value()), acb_imagref(near.value()), step.value(), 4096);
        require(acb_is_exact(near.value()), "a point near the root is not exact");
        auto at = smaller.certify(near.value(), query, 256);
        if (!at) continue;
        ++proved;
        require(at->proof().count == 1 && acb_contains(at->proof().box.value(), exact.value()),
                "a rectangle was proved near the root that does not hold it");
    }
    require(proved >= 1 && proved < 10, "near the root every point was proved or none: the test does not test");
    d::ComplexBall far;
    arb_set_d(acb_realref(far.value()), 0.5);
    require(!smaller.certify(far.value(), query, 256).has_value(), "a rectangle was proved at a point that is no root");
    std::cout << "the finisher's smaller rectangle: asked " << stats.finisher_smaller_asked << ", proved "
              << stats.finisher_smaller_proved << " (the root, and " << proved << " of 10 points near it)\n";
}

// The switch in a solve: the fixture with the root 2^-9 beside the cluster, which the finisher's linear certificate
// refuses. The same roots, no more rounds.
void the_smaller_rectangle_in_a_solve() {
    auto roots = planted();
    roots.push_back({reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)});
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const size_t degree = polynomial.size() - 1;
    const auto input = reference::input(polynomial);
    const auto off = solve(input, 53, false), on = solve(input, 53, false, true);
    uint64_t counted_off = 0, counted_on = 0;
    for (const auto &r : off.result.roots) counted_off += r.count;
    for (const auto &r : on.result.roots) counted_on += r.count;
    require(off.result.goal_met && counted_off == degree && off.stats.finisher_smaller_asked == 0,
            "the solve without the switch did not certify every root, or tried a smaller rectangle");
    require(on.result.goal_met && counted_on == degree, "the solve with the smaller rectangle did not certify every root");
    require(on.stats.rounds <= off.stats.rounds, "the solve with the smaller rectangle took more rounds");
    require(on.stats.finisher_smaller_asked > 0 && on.stats.finisher_smaller_proved > 0,
            "the solve never asked for a smaller rectangle, or none was proved: the test does not test");
    same_roots(off, on, roots);
    std::cout << "the smaller rectangle in a solve: rounds " << off.stats.rounds << " to " << on.stats.rounds
              << ", counted work " << d::counted_work(off.stats.work) * 1e-9 << " to " << d::counted_work(on.stats.work) * 1e-9
              << ", asked " << on.stats.finisher_smaller_asked << ", proved " << on.stats.finisher_smaller_proved << "\n";
}
// PiecewiseRootConfig::search_resume with the smaller rectangle and the places, on the fixture with the root beside
// the cluster: every root certified, the same roots as the solve without a switch, no more rounds than the two
// switches without it; and without the switch nothing kept or resumed.
void the_search_resumed() {
    auto roots = planted();
    roots.push_back({reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)});
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const size_t degree = polynomial.size() - 1;
    const auto input = reference::input(polynomial);
    const auto off = solve(input, 53, false), two = solve(input, 53, false, true, true),
               on = solve(input, 53, false, true, true, true);
    for (const auto *s : {&off, &two})
        require(s->stats.search_resumed_points == 0 && s->stats.search_kept_points == 0,
                "a point of the search was kept or resumed with the switch off");
    uint64_t counted = 0;
    for (const auto &r : on.result.roots) counted += r.count;
    require(on.result.goal_met && counted == degree, "the solve with the search resumed did not certify every root");
    require(on.stats.rounds <= two.stats.rounds, "the solve with the search resumed took more rounds");
    same_roots(off, on, roots);
    std::cout << "the search resumed: rounds " << off.stats.rounds << ", " << two.stats.rounds << " with the two switches, "
              << on.stats.rounds << " with it; points kept " << on.stats.search_kept_points << ", resumed "
              << on.stats.search_resumed_points << "\n";
}
// PiecewiseRootConfig::search_polygon_starts: the circles of a Newton polygon and how the search's free points are
// shared among them, on polygons whose answers are known by hand; then a solve of the study's fixture with the switch.
void the_polygon_starts() {
    const double none = -std::numeric_limits<double>::infinity();
    // x^3 + x^2 + 2^40 x + 2^40 = (x + 1)(x^2 + 2^40): one root of modulus 1, two of modulus 2^20.
    auto circles = d::newton_polygon_circles({40, 40, 0, 0});
    require(circles.size() == 2 && circles[0].multiplicity == 1 && circles[0].log2_radius == 0 &&
                circles[1].multiplicity == 2 && circles[1].log2_radius == 20,
            "the polygon of (x + 1)(x^2 + 2^40) is not one circle of radius 1 and one of radius 2^20, twice");
    // Zero coefficients are left out: x^3 + 1 is one circle of radius 1, three times.
    const auto cubic = d::newton_polygon_circles({0, none, none, 0});
    require(cubic.size() == 1 && cubic[0].multiplicity == 3 && cubic[0].log2_radius == 0,
            "the polygon of x^3 + 1 is not one circle of radius 1, three times");
    require(d::newton_polygon_circles({0, none}).empty(), "a polygon was made from one coefficient");
    // The root near 1 is held: both points go to the circle of radius 2^20.
    auto counts = d::polygon_start_counts(circles, {{0.01, 1}}, 2);
    require(counts == std::vector<size_t>{0, 2}, "the points did not go where the roots are missing");
    // Nothing held: one and two.
    counts = d::polygon_start_counts(circles, {}, 3);
    require(counts == std::vector<size_t>{1, 2}, "the points were not shared by the deficits");
    // Every circle full (the polygon is a guide, not a count): by the multiplicities, the remainder to the larger.
    counts = d::polygon_start_counts(circles, {{0, 1}, {20.3, 2}}, 1);
    require(counts == std::vector<size_t>{0, 1}, "the points were not shared by the multiplicities");
    // A held root of count two far beyond the last circle still goes to the nearest one.
    counts = d::polygon_start_counts(circles, {{90, 2}}, 1);
    require(counts == std::vector<size_t>{1, 0}, "a held root was not taken by the nearest circle");
    // The nearest circle by bisection against the scan it replaced (the first of the nearest), on a polygon of 300
    // circles, at 4,000 moduli from a fixed generator, below, between and above the circles, and at every midpoint
    // (an exact tie, which goes to the smaller radius).
    std::vector<d::PolygonCircle> many;
    for (int c = 0; c < 300; ++c) many.push_back({c * 0.375 - 50, static_cast<size_t>(1 + c % 5)});
    std::vector<double> at;
    uint64_t state = 12345;
    for (int k = 0; k < 4000; ++k) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        at.push_back(static_cast<double>(state >> 11) * 0x1p-53 * 140 - 70);
    }
    for (size_t c = 0; c + 1 < many.size(); ++c) at.push_back((many[c].log2_radius + many[c + 1].log2_radius) / 2);
    for (const auto &c : many) at.push_back(c.log2_radius);
    for (const double x : at) {
        size_t scan = 0;
        for (size_t c = 1; c < many.size(); ++c)
            if (std::abs(many[c].log2_radius - x) < std::abs(many[scan].log2_radius - x)) scan = c;
        require(d::nearest_polygon_circle(many, x) == scan, "the bisection's nearest circle is not the scan's");
    }

    // The solve: the study's fixture with the smaller rectangle and the places, the search's points started on the
    // polygon's circles. Every root certified, the same roots as without, and the switch's points counted.
    auto roots = planted();
    roots.push_back({reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)});
    const auto polynomial = reference::multiply(large_factor(), reference::from_roots(roots));
    const size_t degree = polynomial.size() - 1;
    const auto input = reference::input(polynomial);
    const auto off = solve(input, 53, false), two = solve(input, 53, false, true, true),
               on = solve(input, 53, false, true, true, false, true);
    for (const auto *s : {&off, &two})
        require(s->stats.search_polygon_points == 0, "a point started on the polygon with the switch off");
    uint64_t counted = 0;
    for (const auto &r : on.result.roots) counted += r.count;
    require(on.result.goal_met && counted == degree, "the solve with the polygon's starts did not certify every root");
    require(on.stats.deflation_rounds == 0 || on.stats.search_polygon_points > 0,
            "the search ran with the switch and started no point on the polygon");
    same_roots(off, on, roots);
    std::cout << "the polygon's starts: rounds " << off.stats.rounds << ", " << two.stats.rounds << " with the two switches, "
              << on.stats.rounds << " with it; searches " << two.stats.deflation_rounds << " and "
              << on.stats.deflation_rounds << ", sweeps " << two.stats.deflation_sweeps << " and "
              << on.stats.deflation_sweeps << ", seeds " << two.stats.deflation_seeds << " and " << on.stats.deflation_seeds
              << ", points on the polygon " << on.stats.search_polygon_points << "\n";
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        the_switch(53, true);
        the_switch(100, false);
        the_finishers_longer_certificate();
        {
            // Positive coefficients at a positive centre (the bound is tight there), and a small relative of the
            // fixture (degree 48 times the five roots; the oracle's exact Taylor shift is quadratic in the degree)
            // at its root beside the cluster and at a point that is no root.
            reference::ComplexPolynomial positive;
            for (long j = 0; j <= 40; ++j) positive.push_back({reference::Rational(j + 1), reference::Rational(0)});
            the_smaller_model(positive, {reference::Rational(3, 4), reference::Rational(0)}, true);
            auto roots = planted();
            const reference::Complex beside{reference::Rational(3, 4) + reference::Rational(1, 512), reference::Rational(5, 8)};
            roots.push_back(beside);
            reference::ComplexPolynomial factor;
            for (long j = 0; j <= 48; ++j) factor.push_back({reference::Rational(j == 0 || j == 48 ? 1 : j % 7 - 3),
                                                             reference::Rational(j == 0 || j == 48 ? 0 : j % 5 - 2)});
            const auto fixture = reference::multiply(factor, reference::from_roots(roots));
            the_smaller_model(fixture, beside, false);
            the_smaller_model(fixture, {reference::Rational(47, 64), reference::Rational(-21, 32)}, false);
        }
        the_finishers_smaller_rectangle();
        the_smaller_rectangle_in_a_solve();
        the_search_resumed();
        the_polygon_starts();
        std::cout << "piecewise cluster jets: the switches off and on at 53 and 100 bits, the finisher's longer certificate "
                     "and its smaller rectangle, the search resumed and started on the polygon passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
