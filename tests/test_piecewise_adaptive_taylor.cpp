#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include <flint/fmpz.h>
#include <algorithm>
#include <iostream>

namespace d = certpolysolve::detail;
using reference::require;

// The function a model stands for, G(w) = 2^-s sum_(k = l..u) a_k z^(k - d) on z = c + R w (l..u its band, d its
// divisor's index, 2^s its scale), as its Taylor coefficients in w below `rows`, from that definition and nothing of
// the builder's recurrence: G = B(c + R w) (c + R w)^-q, q = d - l, with B(z) = 2^-s sum_k a_k z^(k - l) a polynomial,
// shifted exactly (acb_poly_taylor_shift), and (c + R w)^-q = c^-q sum_m C(q + m - 1, m) (-R/c)^m w^m, the binomials
// exact integers. For q = 0 the second factor is 1 and G is the band's Taylor polynomial, of degree u - l.
static void model_function(d::ComplexPolynomial &out, const acb_poly_t input, const d::RootModel &model, slong rows,
                           slong precision) {
    d::ComplexPolynomial band, shifted, negative;
    d::ComplexBall coefficient, ratio, power;
    for (slong k=model.lower_index; k<=model.upper_index; ++k) {
        acb_poly_get_coeff_acb(coefficient.value(), input, k);
        acb_mul_2exp_si(coefficient.value(), coefficient.value(), -model.scale);
        acb_poly_set_coeff_acb(band.value(), k-model.lower_index, coefficient.value());
    }
    acb_poly_taylor_shift(shifted.value(), band.value(), model.center.value(), precision); // B(c + x)
    d::RealBall radius_power;
    arb_one(radius_power.value());
    for (slong i=0; i<acb_poly_length(shifted.value()); ++i) { // x = R w
        acb_mul_arb(shifted.value()->coeffs+i, shifted.value()->coeffs+i, radius_power.value(), precision);
        arb_mul(radius_power.value(), radius_power.value(), model.radius.value(), precision);
    }
    const slong q = model.divisor_shift;
    if (!q) {
        acb_poly_truncate(shifted.value(), rows);
        acb_poly_swap(out.value(), shifted.value());
        return;
    }
    acb_inv(power.value(), model.center.value(), precision);
    acb_mul_arb(ratio.value(), power.value(), model.radius.value(), precision);
    acb_neg(ratio.value(), ratio.value());                                                // -R/c
    acb_pow_ui(power.value(), power.value(), static_cast<ulong>(q), precision);          // c^-q
    d::Integer binomial;
    for (slong m=0; m<rows; ++m) {
        fmpz_bin_uiui(binomial.value(), static_cast<ulong>(q+m-1), static_cast<ulong>(m));
        acb_mul_fmpz(coefficient.value(), power.value(), binomial.value(), precision);
        acb_poly_set_coeff_acb(negative.value(), m, coefficient.value());
        acb_mul(power.value(), power.value(), ratio.value(), precision);
    }
    acb_poly_mullow(out.value(), shifted.value(), negative.value(), rows, precision);
}

// A bound on sum_(t >= rows) |G_t|, the rows `model_function` leaves out. For q = 0 none: G is a polynomial of degree
// u - l < rows. For q > 0, Cauchy's estimate on |w| = 2, |G_t| <= 2^-t max_(|w| = 2) |G(w)|, summed: at most
// 2^(1 - rows) times that maximum, which is at most 2^-s sum_k |a_k| |z|^(k - d) at the |z| of |w| = 2 that makes each
// term largest: |c| + 2R for k >= d, |c| - 2R for k < d. G is analytic on |w| <= 2: the builder takes a divisor other
// than the band's lowest only on rings with 8 R <= gamma = |c|, so there |z| >= |c| - 2R >= 6 R > 0 (and the test
// requires |c| > 2R).
static void beyond_rows(d::RealBall &out, const acb_poly_t input, const d::RootModel &model, slong rows,
                        slong precision) {
    arb_zero(out.value());
    if (!model.divisor_shift) return;
    d::RealBall modulus, near, far, power, size;
    d::Float upper;
    d::ComplexBall coefficient;
    acb_abs(modulus.value(), model.center.value(), precision);
    arb_mul_2exp_si(near.value(), model.radius.value(), 1);
    arb_add(far.value(), modulus.value(), near.value(), precision);
    arb_sub(near.value(), modulus.value(), near.value(), precision);
    require(arb_is_positive(near.value()), "a model about another divisor has a chart that reaches the origin at |w| = 2");
    const slong divisor = model.divisor_index();
    for (slong k=model.lower_index; k<=model.upper_index; ++k) {
        acb_poly_get_coeff_acb(coefficient.value(), input, k);
        acb_get_abs_ubound_arf(upper.value(), coefficient.value(), precision);
        arb_set_arf(size.value(), upper.value());
        arb_pow_ui(power.value(), k>=divisor ? far.value() : near.value(), static_cast<ulong>(std::abs(k-divisor)), precision);
        if (k<divisor) arb_inv(power.value(), power.value(), precision);
        arb_addmul(out.value(), size.value(), power.value(), precision);
    }
    arb_mul_2exp_si(out.value(), out.value(), 1-rows-model.scale);
    arb_get_ubound_arf(upper.value(), out.value(), precision);
    arb_set_arf(out.value(), upper.value());
}

// Compare with a full, independently computed Taylor expansion of the function the model stands for, including all
// the terms the streaming construction omits, about the band's lowest index (middle_divisor off) and about the
// divisor the builder chooses (on). Input balls exercise coefficient uncertainty as well as cancellation and complex
// coefficients.
static void full_shift_oracle(bool uncertain, bool fixed_fft, bool middle) {
    d::ComplexPolynomial input;
    d::ComplexBall coefficient;
    constexpr slong degree = 257, precision = 256;
    for (slong j=0; j<=degree; ++j) {
        acb_set_si_si(coefficient.value(), j%7-3, j%5-2);
        if (j==0 || j==degree) acb_one(coefficient.value());
        if (uncertain && j && j<degree) {
            arb_add_error_2exp_si(acb_realref(coefficient.value()), -220);
            arb_add_error_2exp_si(acb_imagref(coefficient.value()), -219);
        }
        acb_poly_set_coeff_acb(input.value(), j, coefficient.value());
    }
    auto config = d::maintained_piecewise_config();
    config.adaptive_taylor = true;
    config.error_components = true;
    config.source_finisher = false;
    config.fixed_fft = fixed_fft;
    config.middle_divisor = middle;
    d::PiecewiseRootStatistics stats;
    cps_options options;
    size_t checked = 0, truncated = 0, divided = 0;
    const auto inspect = [&](const d::RootModel &model) {
        const slong local_degree = acb_poly_degree(model.polynomial.value());
        divided += model.divisor_shift != 0;
        // Every row of the band's Taylor polynomial (q = 0), and for a series 64 rows past the model's and the band's
        // length; the rest is bounded by beyond_rows.
        const slong rows = std::max(model.upper_index-model.lower_index, local_degree)+65;
        d::ComplexPolynomial expected;
        model_function(expected, input.value(), model, rows, precision+128);
        d::RealBall beyond, norm, tail;
        beyond_rows(beyond, input.value(), model, rows, precision+128);
        d::Float upper;
        arb_set(tail.value(), beyond.value());
        for (slong j=0; j<rows; ++j) {
            acb_poly_get_coeff_acb(coefficient.value(), expected.value(), j);
            if (j<=local_degree) {
                d::ComplexBall streamed;
                acb_poly_get_coeff_acb(streamed.value(), model.polynomial.value(), j);
                require(acb_overlaps(coefficient.value(), streamed.value()),
                        "adaptive coefficient disagrees with full Taylor shift");
            } else {
                acb_get_abs_ubound_arf(upper.value(), coefficient.value(), precision+128);
                arb_set_arf(norm.value(), upper.value());
                arb_add(tail.value(), tail.value(), norm.value(), precision+128);
            }
        }
        require(arb_le(tail.value(), model.taylor_model_error.value()),
                "stored adaptive tail excludes a full-shift coefficient tail");
        require(model.taylor_error_order > local_degree,
                "Taylor provenance does not cover the constructed polynomial");
        // Check the complete original polynomial, including both omitted
        // coefficient bands. Coefficient-ball uncertainty is distinct from
        // the analytic remainder and is charged explicitly below.
        for (slong radial_shift : {0, -1, -2}) for (unsigned direction=0;direction<4;++direction) {
            d::ComplexBall w,z,source,value,midpoint,monomial,difference;
            acb_set_si_si(w.value(), direction==0?1:direction==2?-1:0,
                                      direction==1?1:direction==3?-1:0);
            acb_mul_2exp_si(w.value(),w.value(),radial_shift);
            acb_mul_arb(z.value(),w.value(),model.radius.value(),precision+128);
            acb_add(z.value(),z.value(),model.center.value(),precision+128);
            acb_poly_evaluate(source.value(),input.value(),z.value(),precision+128);
            acb_pow_ui(monomial.value(),z.value(),static_cast<ulong>(model.divisor_index()),precision+128);
            acb_div(source.value(),source.value(),monomial.value(),precision+128);
            acb_mul_2exp_si(source.value(),source.value(),-model.scale);
            acb_poly_evaluate(value.value(),model.polynomial.value(),w.value(),precision+128);
            acb_get_mid(midpoint.value(),value.value());
            acb_sub(difference.value(),source.value(),midpoint.value(),precision+128);
            d::RealBall applied_tail;
            d::RealBall bound=d::root_model_error(model,z.value(),precision+128,nullptr,nullptr,&applied_tail);
            d::RealBall real_radius,imag_radius,residual;
            arb_get_rad_arb(real_radius.value(),acb_realref(value.value()));
            arb_get_rad_arb(imag_radius.value(),acb_imagref(value.value()));
            arb_add(bound.value(),bound.value(),real_radius.value(),precision+128);
            arb_add(bound.value(),bound.value(),imag_radius.value(),precision+128);
            acb_get_abs_ubound_arf(upper.value(),difference.value(),precision+128);
            arb_set_arf(residual.value(),upper.value());
            require(arb_le(residual.value(),bound.value()),
                    "full original polynomial lies outside analytic plus arithmetic model error");
            if (radial_shift<0) {
                // Directly sum the full-shift omitted coefficients at this
                // radius. This oracle does not use the geometric row bound.
                // The rows past the expansion's, at |w| <= r <= 1: at most r^rows times their sum at |w| = 1.
                d::RealBall actual_tail,norm;
                arb_mul_2exp_si(actual_tail.value(),beyond.value(),rows*radial_shift);
                for (slong j=local_degree+1;j<rows;++j) {
                    acb_poly_get_coeff_acb(coefficient.value(),expected.value(),j);
                    acb_get_abs_ubound_arf(upper.value(),coefficient.value(),precision+128);
                    arb_set_arf(norm.value(),upper.value());
                    arb_mul_2exp_si(norm.value(),norm.value(),j*radial_shift);
                    arb_add(actual_tail.value(),actual_tail.value(),norm.value(),precision+128);
                }
                require(arb_le(actual_tail.value(),applied_tail.value()),
                        "pointwise Taylor remainder excludes exact shifted tail");
            }
        }
        // Coordinate invariance is tested on the same original-coordinate
        // rectangle, including uncertain geometry, through both owned models.
        d::RealBall fraction;arb_set_d(fraction.value(),0.5);
        auto uncertain_model=model;
        arb_add_error_2exp_si(acb_realref(uncertain_model.center.value()),-220);
        arb_add_error_2exp_si(uncertain_model.radius.value(),-221);
        const auto restricted=d::restricted_root_model(uncertain_model,fraction,precision);
        d::ComplexBall rectangle=uncertain_model.center;
        d::RealBall offset;
        arb_mul_2exp_si(offset.value(),uncertain_model.radius.value(),-3);
        arb_add(acb_realref(rectangle.value()),acb_realref(rectangle.value()),offset.value(),precision);
        arb_add_error_2exp_si(acb_imagref(rectangle.value()),-150);
        const auto outer_bound=d::root_model_error(uncertain_model,rectangle.value(),precision);
        const auto inner_bound=d::root_model_error(restricted,rectangle.value(),precision);
        require(arb_overlaps(outer_bound.value(),inner_bound.value()),
                "Taylor bound changed under exact dyadic chart restriction");
        if (local_degree < std::min<slong>(model.upper_index-model.lower_index, 128)) ++truncated;
        ++checked;
        return true;
    };
    // Real and imaginary axis charts from every radial band exercise the FFT
    // sign/index convention as well as dynamic range, without thousands of
    // dense shifts. A positive-real chart alone cannot detect a phase reversal.
    require(d::piecewise_root_models(input.value(),16,precision,options,stats,inspect,
        [](const auto &m) { return (arb_is_zero(acb_imagref(m.center.value())) &&
                                   arb_is_positive(acb_realref(m.center.value()))) ||
                                  (arb_is_zero(acb_realref(m.center.value())) &&
                                   arb_is_positive(acb_imagref(m.center.value()))); }, config),
        "adaptive model construction failed");
    require(checked>0 && truncated>0, "adaptive oracle never exercised early truncation");
    // With the switch on the input has rings that take another divisor (more than bits + 16 terms in the band, and
    // 8 R <= gamma), so the oracle checks series as well as polynomials; with it off, none.
    require(stats.divisor_models==divided, "the count of models about another divisor is not the models'");
    if (middle) require(divided>0 && divided<checked, "the divisor's oracle met no model about another divisor");
    else require(divided==0, "a model left the band's lowest index with the switch off");
    // The fixed-point transform takes every transform (256 bits at these lengths are within its largest word), so
    // no ball transform remains; without it none is fixed-point.
    if (fixed_fft) require(stats.fft_fixed_accepted>0 && stats.fft_fixed_declined==0 &&
                           stats.fft_fixed_accepted==stats.fft_transforms,
                           "full-source oracle left a ball transform beside the fixed-point one");
    else require(stats.fft_fixed_accepted==0, "a fixed-point transform ran with its switch off");
}

static void exact_roots_and_continuation() {
    // Exact, independently known roots include a close pair and complex affine
    // transforms. Resumption and a stronger query must retain the same roots.
    using namespace reference;
    const Rational epsilon=power2(-18);
    std::vector<Complex> roots{{1}, {1+epsilon}, {-2,1}, {3,-2}, {0,2}, {-3,-3}};
    for (auto &z:roots) z=z*Complex(Rational(3)/8,Rational(1)/4)+Complex(2,-1);
    const auto input=reference::input(from_roots(roots));
    {
        auto config=d::maintained_piecewise_config();
        config.adaptive_taylor = config.interior_proposals = true;
        d::PiecewiseRootState state(certpolysolve::detail::dense(*input.get()),config);
        cps_options options; options.goal=CPS_ROOT_APPROXIMATION; options.work_units=7;
        (void)state.advance(options);
        options.work_units=UINT64_MAX;
        for (auto bits:{53u,96u}) {
            options.bits=bits;
            const auto result=state.advance(options);
            require(result.goal_met && result.roots.size()==roots.size(), "adaptive continuation lost roots");
            for (const auto &r:result.roots) {
                size_t count=0;
                for (const auto &z:roots) {
                    d::Rational real,imag;
                    fmpq_set_str(real.value(),z.real.str().c_str(),10);
                    fmpq_set_str(imag.value(),z.imag.str().c_str(),10);
                    count+=arb_contains_fmpq(acb_realref(r.box.value()),real.value()) &&
                           arb_contains_fmpq(acb_imagref(r.box.value()),imag.value());
                }
                require(count==r.count,"adaptive certificate excludes its exact planted root");
            }
        }
    }
}

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        for (bool middle:{false,true}) for (bool uncertain:{false,true}) for (bool fixed:{false,true})
            full_shift_oracle(uncertain,fixed,middle);
        exact_roots_and_continuation();
        std::cout << "adaptive Taylor full-shift, uncertain-input and continuation checks passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
