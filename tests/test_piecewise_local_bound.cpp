#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "numeric/models/coefficient_envelope.hpp"
#include <iostream>

namespace d = certpolysolve::detail;
using namespace reference;

static d::RealBall direct_bound(const d::ComplexPolynomial &p, const d::RootModel &m,
                               const d::ComplexBall &rectangle) {
    d::Float lo, hi, coefficient;
    acb_get_abs_lbound_arf(lo.value(), rectangle.value(), 256);
    acb_get_abs_ubound_arf(hi.value(), rectangle.value(), 256);
    d::RealBall result, radius, term, power;
    for (slong j = 0; j <= acb_poly_degree(p.value()); ++j) {
        if (j >= m.lower_index && j <= m.upper_index) continue;
        acb_get_abs_ubound_arf(coefficient.value(), p.value()->coeffs + j, 256);
        arb_set_arf(term.value(), coefficient.value());
        const slong exponent = j - m.lower_index;
        arb_set_arf(radius.value(), exponent < 0 ? lo.value() : hi.value());
        arb_pow_ui(power.value(), radius.value(), static_cast<ulong>(std::abs(exponent)), 256);
        if (exponent < 0) arb_div(term.value(), term.value(), power.value(), 256);
        else arb_mul(term.value(), term.value(), power.value(), 256);
        arb_add(result.value(), result.value(), term.value(), 256);
    }
    arb_mul_2exp_si(result.value(), result.value(), -m.scale);
    return result;
}

static void whole_rectangle_and_lifetime() {
    d::ComplexPolynomial original;
    d::ComplexBall coefficient;
    for (slong j = 0; j <= 64; ++j) {
        acb_set_si_si(coefficient.value(), j % 5 - 2, j % 7 - 3);
        acb_mul_2exp_si(coefficient.value(), coefficient.value(), (j % 9) - 4);
        if (j == 0 || j == 64) acb_one(coefficient.value());
        else {
            // The envelope must include uncertain coefficients, including
            // balls that contain zero, not only their midpoints.
            arb_add_error_2exp_si(acb_realref(coefficient.value()), -20);
            arb_add_error_2exp_si(acb_imagref(coefficient.value()), -19);
        }
        acb_poly_set_coeff_acb(original.value(), j, coefficient.value());
    }
    d::RootModel retained;
    {
        d::ComplexPolynomial input;
        acb_poly_set(input.value(), original.value());
        d::PiecewiseRootStatistics statistics;
        d::PiecewiseRootConfig config;
        config.local_band_error = true;
        d::PiecewiseModelCursor cursor(input.value(), 8, 192, statistics, {}, config);
        cps_options query;
        for (;;) {
            const auto step = cursor.advance(query);
            require(step != d::PiecewiseModelStep::Refused && step != d::PiecewiseModelStep::Done,
                    "test polynomial supplied no model");
            if (step == d::PiecewiseModelStep::Model) break;
        }
        retained = cursor.model();
        require(bool(retained.error_envelope), "model lacks an owning envelope");
        acb_poly_zero(input.value());
    }
    // The copied model remains usable after both input and cursor destruction.
    // Test both tails, each individual tail, and exact empty omitted bands.
    for (const auto [lower, upper] : {std::pair<slong, slong>{7, 49}, {0, 49}, {7, 64}, {0, 64}}) {
        retained.lower_index = lower;
        retained.upper_index = upper;
        retained.scale = 11;
        for (const auto [real, imag] : {std::pair<double, double>{1, 0}, {0, 2}, {-1, 2}, {0.125, -0.25}}) {
            d::ComplexBall rectangle;
            acb_set_d_d(rectangle.value(), real, imag);
            arb_add_error_2exp_si(acb_realref(rectangle.value()), -9);
            arb_add_error_2exp_si(acb_imagref(rectangle.value()), -8);
            const auto bound = d::local_omitted_band_bound(retained, rectangle.value());
            require(bool(bound), "finite origin-excluding rectangle refused");
            const auto direct = direct_bound(original, retained, rectangle);
            // Shared stopping/proof arithmetic retains the unchanged Taylor
            // error and uses the global bound unless provably smaller.
            retained.error = *bound;
            arb_mul_2exp_si(retained.error.value(), retained.error.value(), 2);
            arb_set_d(retained.taylor_model_error.value(), 0.125);
            arb_add(retained.error.value(), retained.error.value(), retained.taylor_model_error.value(), 256);
            const auto combined = d::root_model_error(retained, rectangle.value(), 256);
            d::RealBall expected = direct;
            arb_add(expected.value(), expected.value(), retained.taylor_model_error.value(), 256);
            require(arb_ge(combined.value(), expected.value()), "combined error lost a remainder component");
            require((arb_is_zero(bound->value()) && arb_is_zero(direct.value())) ||
                    arb_ge(bound->value(), direct.value()), "local envelope underestimates direct whole-box sum");
        }
    }
    d::ComplexBall origin;
    arb_add_error_2exp_si(acb_realref(origin.value()), -100);
    arb_add_error_2exp_si(acb_imagref(origin.value()), -100);
    retained.lower_index = 1;
    require(!d::local_omitted_band_bound(retained, origin.value()), "negative powers admitted the origin");
    retained.lower_index = 0;
    retained.upper_index = 64;
    const auto empty = d::local_omitted_band_bound(retained, origin.value());
    require(empty && arb_is_zero(empty->value()), "empty bands acquired a nonzero error");
    retained.error_envelope.reset();
    require(!d::local_omitted_band_bound(retained, origin.value()), "missing snapshot invented a bound");
}

static void original_polynomial_certificates() {
    const std::vector<Complex> roots{{1}, {2}, {-1, 2}, {2, -3}, {-2, -1}, {1, 4}};
    for (const auto &scale : {Complex(1), Complex(Rational(1)/8), Complex(0, 2)})
        for (const auto &shift : {Complex(0), Complex(2, -1)}) {
            std::vector<Complex> transformed;
            for (const auto &z : roots) transformed.push_back(z * scale + shift);
            const auto polynomial = from_roots(transformed);
            auto input = reference::input(polynomial);
            d::PiecewiseRootConfig config;
            config.local_band_error = true;
            config.aligned_polish = config.reuse_polish = true;
            config.error_components = true;
            config.durable_ownership = config.reuse_guards = config.recover_discovery = true;
            d::PiecewiseRootStatistics statistics;
            cps_options query;
            query.goal = CPS_ROOT_APPROXIMATION;
            const auto result = d::solve_piecewise_roots(certpolysolve::detail::dense(*input.get()), query, statistics, config);
            require(result.goal_met && d::disjoint(result.roots), "local-bound solve lost coverage");
            uint64_t count = 0;
            for (const auto &root : result.roots) {
                auto endpoint = [](const d::Endpoint &e) {
                    return reference::endpoint(certpolysolve::Dyadic{e.mantissa_text(), e.exponent_text()});
                };
                require(rectangle_count(polynomial, endpoint(root.endpoints[0]), endpoint(root.endpoints[1]),
                          endpoint(root.endpoints[2]), endpoint(root.endpoints[3])) == root.count,
                        "local-bound certificate failed independent exact winding");
                count += root.count;
            }
            require(count == transformed.size() && statistics.certificate.model_error.local_band_attempts > 0,
                    "local-bound test missed the certificate path");
        }
}

// The envelope's bound as the finisher's windows ask for it (FinisherWindows::prepare): the terms below a window
// l..u at the cell's inner radius and the terms above it at the outer one, each over z^l. Against the sums computed
// term by term: never below them, on envelopes of several shapes, windows and radii; and on two cases made so that
// the bound has no room (one term left out on a side, its size just under a power of two, the radius chosen so that
// the term's exponent is just under an integer), within one part in a thousand of the sum. A bound half of what it
// should be fails the second kind; one too small by any factor fails the first wherever the envelope is tight.
static void windows_tails() {
    const auto tail = [](const d::ComplexPolynomial &p, slong lo, slong hi, const d::RealBall &r, slong shift) {
        d::RealBall sum, term, power;
        d::Float size;
        for (slong j = lo; j <= hi; ++j) {
            acb_get_abs_ubound_arf(size.value(), p.value()->coeffs + j, 256);
            arb_set_arf(term.value(), size.value());
            arb_pow_ui(power.value(), r.value(), static_cast<ulong>(std::abs(j - shift)), 256);
            if (j < shift) arb_div(term.value(), term.value(), power.value(), 256);
            else arb_mul(term.value(), term.value(), power.value(), 256);
            arb_add(sum.value(), sum.value(), term.value(), 256);
        }
        return sum;
    };
    size_t compared = 0;
    // Shapes: coefficients of one size, 1/sqrt(j!)-like (heights falling ever faster), a tent, and gaps of zeros.
    for (unsigned shape = 0; shape < 4; ++shape) {
        const slong degree = 96;
        d::ComplexPolynomial p;
        d::ComplexBall coefficient;
        for (slong j = 0; j <= degree; ++j) {
            const slong height = shape == 0 ? (j * 7) % 3 : shape == 1 ? -(j * j) / 9 : shape == 2 ? -3 * std::abs(j - 40)
                                                                                          : (j % 5 ? -100000 : j / 4);
            if (shape == 3 && j % 5 && j != degree) continue;
            acb_set_si_si(coefficient.value(), 3 + (j % 4), (j % 3) - 1);
            acb_mul_2exp_si(coefficient.value(), coefficient.value(), height);
            acb_poly_set_coeff_acb(p.value(), j, coefficient.value());
        }
        const d::CoefficientEnvelope envelope(p.value());
        for (const auto [lower, upper] : {std::pair<slong, slong>{10, 80}, {1, 95}, {30, 31}, {0, 50}, {45, 96}})
            for (const double log_radius : {-2.0, -0.37, 0.0, 0.5, 1.25, 3.0}) {
                d::RealBall inner, outer, bound, sum;
                arb_set_d(inner.value(), std::exp2(log_radius));
                arb_set_d(outer.value(), std::exp2(log_radius + 0.125));
                if (lower > 0) {
                    envelope.bound(bound.value(), 0, lower - 1, inner.value(), lower, 0);
                    sum = tail(p, 0, lower - 1, inner, lower);
                    require(arb_ge(bound.value(), sum.value()), "the envelope's bound is below the terms under a window");
                    ++compared;
                }
                if (upper < degree) {
                    envelope.bound(bound.value(), upper + 1, degree, outer.value(), lower, 0);
                    sum = tail(p, upper + 1, degree, outer, lower);
                    require(arb_ge(bound.value(), sum.value()), "the envelope's bound is below the terms above a window");
                    ++compared;
                }
            }
    }
    // No room: p = c + x^8 + c x^16, c = (2^52 - 1) 2^-52 2^k. The window 1..15 leaves out one term on each side.
    for (const slong k : {-40, 0, 37}) {
        d::ComplexPolynomial p;
        d::ComplexBall coefficient;
        arb_set_si(acb_realref(coefficient.value()), (slong(1) << 52) - 1);
        acb_mul_2exp_si(coefficient.value(), coefficient.value(), k - 52);
        acb_poly_set_coeff_acb(p.value(), 0, coefficient.value());
        acb_poly_set_coeff_acb(p.value(), 16, coefficient.value());
        acb_poly_set_coeff_si(p.value(), 8, 1);
        const d::CoefficientEnvelope envelope(p.value());
        d::RealBall inner, outer, bound, sum, room, slack;
        arb_set_d(slack.value(), 1.001);
        // Below the window the term is c / r: r just above 2 makes its exponent just under k - 1. Above it the term
        // is c r^15: r just under 2 makes its exponent just under k + 15.
        arb_set_d(inner.value(), 2 + 0x1p-20);
        arb_set_d(outer.value(), 2 - 0x1p-24);
        envelope.bound(bound.value(), 0, 0, inner.value(), 1, 0);
        sum = tail(p, 0, 0, inner, 1);
        arb_mul(room.value(), sum.value(), slack.value(), 256);
        require(arb_ge(bound.value(), sum.value()) && arb_le(bound.value(), room.value()),
                "the bound of one term under a window is not that term");
        envelope.bound(bound.value(), 16, 16, outer.value(), 1, 0);
        sum = tail(p, 16, 16, outer, 1);
        arb_mul(room.value(), sum.value(), slack.value(), 256);
        require(arb_ge(bound.value(), sum.value()) && arb_le(bound.value(), room.value()),
                "the bound of one term above a window is not that term");
        compared += 2;
    }
    std::cout << compared << " tails beside a window are bounded by the envelope, six of them with no room\n";
}

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        whole_rectangle_and_lifetime();
        original_polynomial_certificates();
        windows_tails();
        std::cout << "local band bounds, uncertainty, lifetime and original-input counts passed\n";
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
