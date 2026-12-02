#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "address_space_cap.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "numeric/models/coefficient_envelope.hpp"
#include <iostream>

namespace d=certpolysolve::detail;
using reference::require;

// These coefficients have unit modulus above the constant. Multiplying z by 2^tilt preserves that
// two-vertex envelope up to a change of log-radius origin and tests very large signed source exponents.
static d::ComplexPolynomial dense_phase(slong n, slong exponent, slong tilt = 0) {
    d::ComplexPolynomial p;
    d::ComplexBall a;
    acb_one(a.value());
    acb_mul_2exp_si(a.value(), a.value(), exponent);
    acb_poly_set_coeff_acb(p.value(), 0, a.value());
    for (slong j = 1; j <= n; ++j) {
        if (j % 2)
            acb_set_si(a.value(), j % 3 ? 1 : -1);
        else
            acb_set_si_si(a.value(), 0, j % 5 ? -1 : 1);
        acb_mul_2exp_si(a.value(), a.value(), j * tilt);
        acb_poly_set_coeff_acb(p.value(), j, a.value());
    }
    return p;
}

static void clipped_terminal_window() {
    constexpr slong n = 62, bits = 16, precision = 192;
    constexpr auto guarded = d::PiecewiseRingPolicy::BoundTerminalWork;
    const auto p = dense_phase(n, 37);
    const auto before = d::estimate_piecewise_models(p.value(), bits);
    const auto after = d::estimate_piecewise_models(p.value(), bits, {}, {}, guarded);
    require(before.available && after.available && before.models == 524704 && after.models == 448 &&
            before.rings == after.rings && before.models - after.models == 524288 - 32,
            "the exact power-of-two-endpoint witness lost its measured last-ring geometry");
    d::PiecewiseRootConfig config;
    config.local_band_error = true;
    config.interior_proposals = true;
    cps_options options;
    options.temporary_bytes = 64ull << 20;
    // The thin grid's fixed FFT scratch exceeds this allowance before any of its models can be allocated.
    d::PiecewiseRootStatistics clipped_stats;
    uint64_t clipped_count = 0;
    const bool clipped_built = d::piecewise_root_models(p.value(), bits, precision, options, clipped_stats,
        [&](const auto &) {
            ++clipped_count;
            return true;
        }, {}, config);
    require(!clipped_built && clipped_stats.storage_refusals == 1 && clipped_count == before.models - 524288,
            "the clipped terminal grid did not stop at its declared scratch allowance");
    config.ring_policy = guarded;
    d::PiecewiseRootStatistics stats;
    uint64_t count = 0;
    d::RootModel last;
    const bool built = d::piecewise_root_models(p.value(), bits, precision, options, stats,
        [&](const auto &model) {
            if (++count == after.models) last = model;
            return true;
        }, {}, config);
    require(built && stats.storage_refusals == 0 && count == after.models,
            "the estimate and actual regular construction disagree");
    require(last.lower_index == 53 && last.upper_index == n, "missing regular final chart");
    d::RealBall inner, outer, gamma, uncertainty, near, sum, power;
    // The exact two-vertex band rule ends at 4 and starts the final ring at 4 − 1/19803.
    arb_set_ui(inner.value(), 79211);
    arb_div_ui(inner.value(), inner.value(), 19803, 256);
    arb_set_ui(outer.value(), 2);
    arb_pow(inner.value(), outer.value(), inner.value(), 256);
    arb_set_ui(outer.value(), 16);
    acb_abs(gamma.value(), last.center.value(), 256);
    // A deliberately loose center uncertainty for an order-one radius at 192 bits.
    arb_set_d(uncertainty.value(), 0.001);
    require(d::piecewise_annulus_covered(inner, outer, gamma, last.radius, 32, uncertainty, 256),
            "the larger chart grid misses part of the original tiny annulus");
    arb_sub(near.value(), gamma.value(), last.radius.value(), 256);
    require(arb_is_positive(near.value()), "the larger chart reaches the origin");
    // All omitted indices are below the band, so the maximum of each divided monomial is at the least radius.
    // Sum the actual terms without the envelope at a higher precision.
    for (slong j = 0; j < last.lower_index; ++j) {
        arb_pow_ui(power.value(), near.value(), static_cast<ulong>(last.divisor_index() - j), 256);
        arb_inv(power.value(), power.value(), 256);
        if (j == 0) arb_mul_2exp_si(power.value(), power.value(), 37);
        arb_add(sum.value(), sum.value(), power.value(), 256);
    }
    arb_mul_2exp_si(sum.value(), sum.value(), -last.scale);
    require(arb_le(sum.value(), last.omitted_band_error.value()), "expanded-disk omitted bound lost source terms");
    const auto moderate = dense_phase(96, 23);
    const auto unmodified = d::estimate_piecewise_models(moderate.value(), bits);
    const auto within_budget = d::estimate_piecewise_models(moderate.value(), bits, {}, {}, guarded);
    require(unmodified.available && within_budget.available && unmodified.models == within_budget.models &&
            unmodified.local_work == within_budget.local_work &&
            unmodified.construction_work == within_budget.construction_work,
            "the aggregate guard moved a fourfold grid whose charge fits in the other rings");
    const auto held_out = dense_phase(176, 122);
    require(d::estimate_piecewise_models(held_out.value(), bits).models == 263456 &&
            d::estimate_piecewise_models(held_out.value(), bits, {}, {}, guarded).models == 1344,
            "the independent degree-176 two-vertex envelope lost the terminal guard");
    // At log-radius 2^30 the fast count declines on the tiny final width. The 96-bit count used
    // by construction must still work. Reserve enough signed bits for degree times tilt on a smaller word.
    constexpr slong tilt_size = slong{1} << std::min(30, std::numeric_limits<slong>::digits - 8);
    for (slong tilt : {-tilt_size, tilt_size}) {
        const auto shifted = dense_phase(n, 37, tilt);
        const auto original = d::estimate_piecewise_models(shifted.value(), bits);
        const auto limited = d::estimate_piecewise_models(shifted.value(), bits, {}, {}, guarded);
        require(original.available && limited.available && original.rings == limited.rings &&
                original.models > limited.models && limited.models == after.models,
                "the extreme signed source exponents lost the bounded regular grid");
    }
}

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        clipped_terminal_window();
        {
            auto p = dense_phase(62, 37);
            const d::CoefficientEnvelope envelope(p.value());
            for (const auto policy : {d::PiecewiseRingPolicy::ClipAtWindow, d::PiecewiseRingPolicy::BoundTerminalWork}) {
                for (const slong bits : {16, 32, 64}) {
                    const auto owned = d::estimate_piecewise_models(p.value(), bits, {}, {}, policy);
                    const auto shared = d::estimate_piecewise_rung(envelope, bits, {}, policy);
                    require(owned.available && shared.models == owned.models && shared.rings == owned.rings &&
                            shared.construction_work == owned.construction_work && shared.local_work == owned.local_work,
                            "retained source envelope changed a rung's full cost or explicit ring policy");
                }
            }
            // (100−80)·300 + 100·40 = 100·100. One fewer hard owner exceeds the same budget.
            require(d::partial_refinement_fits(100, 80, 100, 300, 40) &&
                    !d::partial_refinement_fits(100, 79, 100, 300, 40) &&
                    !d::partial_refinement_fits(100, 101, 100, 300, 40) &&
                    !d::partial_refinement_fits(100, 0, 100, 300, 40),
                    "near-complete price credited the wrong number of distinct roots");
            constexpr uint64_t maximum = UINT64_MAX - 1;
            require(d::partial_refinement_fits(maximum, maximum, maximum, maximum, maximum) &&
                    !d::partial_refinement_fits(maximum, 1, maximum, maximum, maximum) &&
                    !d::partial_refinement_fits(100, 100, UINT64_MAX, 300, 40),
                    "overflow or a saturated dry estimate accepted an unaffordable rung");
        }
        d::RealBall inner,outer,gamma,radius,uncertainty;
        arb_one(inner.value());arb_set_si(outer.value(),2);
        arb_set_d(gamma.value(),1.5);arb_set_d(radius.value(),0.75);
        require(!d::piecewise_annulus_covered(inner,outer,gamma,radius,8,uncertainty,128),
                "eight charts leave uncovered corners of this annulus");
        require(d::piecewise_annulus_covered(inner,outer,gamma,radius,16,uncertainty,128),
                "sixteen charts should cover the entire annulus");
        arb_set_d(uncertainty.value(),0.5);
        require(!d::piecewise_annulus_covered(inner,outer,gamma,radius,16,uncertainty,128),
                "coverage ignored uncertain chart centers");
        // Strict coverage still succeeds with small radial and center balls.
        arb_set_d(uncertainty.value(),0.001);
        arb_add_error_2exp_si(inner.value(),-10);arb_add_error_2exp_si(outer.value(),-10);
        require(d::piecewise_annulus_covered(inner,outer,gamma,radius,16,uncertainty,128),
                "outward coverage rejected a well-separated valid cover");

        d::ComplexPolynomial polynomial;
        for(slong j=0;j<=257;++j)acb_poly_set_coeff_si(polynomial.value(),j,j%5-2);
        acb_poly_set_coeff_si(polynomial.value(),0,1);acb_poly_set_coeff_si(polynomial.value(),257,1);
        d::PiecewiseRootStatistics stats;
        auto config=d::maintained_piecewise_config();
        config.interior_proposals = config.adaptive_taylor = true;
        cps_options options;
        require(d::piecewise_root_models(polynomial.value(),16,192,options,stats,
            [](const auto &m){
                d::RealBall one;arb_one(one.value());
                require(arb_is_positive(m.proposal_radius.value()) && arb_lt(m.proposal_radius.value(),one.value()),
                        "covered proposal radius was not proved inside the chart");
                return acb_poly_degree(m.polynomial.value())>=0;
            },{},config),
            "proved cover failed to construct models");
        // Use independent planted roots, not the local model, to check counts.
        using namespace reference;
        const std::vector<Complex> roots{{1},{-2,1},{3,-2},{1,1},{-1,-1},{4,2},{Rational(1)/8,0}};
        const auto input=reference::input(from_roots(roots));
        options.goal=CPS_ROOT_APPROXIMATION;options.work_units=UINT64_MAX;
        const auto result=d::solve_piecewise_roots(certpolysolve::detail::dense(*input.get()),options,stats,config);
        require(result.goal_met && result.roots.size()==roots.size(),"covered proposal disks lost roots");
        require(stats.core_proposal_models>0,"covered proposal representation was not exercised");
        for(const auto &r:result.roots) {
            size_t count=0;
            for(const auto &z:roots) {
                d::Rational re,im;fmpq_set_str(re.value(),z.real.str().c_str(),10);fmpq_set_str(im.value(),z.imag.str().c_str(),10);
                count+=arb_contains_fmpq(acb_realref(r.box.value()),re.value()) && arb_contains_fmpq(acb_imagref(r.box.value()),im.value());
            }
            require(count==r.count,"angular proposal bypassed original-input count");
        }
        d::PiecewiseRootState state(certpolysolve::detail::dense(*input.get()), config);
        options.work_units = 7;
        (void)state.advance(options);
        options.work_units = UINT64_MAX;
        options.bits = 96;
        const auto admitted = state.advance(options);
        require(admitted.goal_met && admitted.roots.size()==roots.size(),
                "resumed interior proposals lost exact roots under a tighter query");
        for(const auto &r:admitted.roots) {
            size_t count=0;
            for(const auto &z:roots) {
                d::Rational re,im;fmpq_set_str(re.value(),z.real.str().c_str(),10);fmpq_set_str(im.value(),z.imag.str().c_str(),10);
                count+=arb_contains_fmpq(acb_realref(r.box.value()),re.value()) && arb_contains_fmpq(acb_imagref(r.box.value()),im.value());
            }
            require(count==r.count,"resumed interior proposals bypassed original-input count");
        }
        // Rings are made where terms meet, not across stretches where a single
        // term dominates (there the polynomial has no root). x^3 + 2^e x - 1,
        // e = 2^30 + 6: roots near 2^-e and 2^(e/2), and 1.6e9 octaves between
        // them. With a ring for every octave the list could not be allocated
        // (explicit piecewise ended in an allocation error); now there are
        // about a hundred rings.
        {
            const AddressSpaceCap cap(4ull << 30);
            d::ComplexPolynomial wide;
            d::ComplexBall big;
            acb_one(big.value());
            acb_mul_2exp_si(big.value(), big.value(), (slong(1) << 30) + 6);
            acb_poly_set_coeff_si(wide.value(), 0, -1);
            acb_poly_set_coeff_acb(wide.value(), 1, big.value());
            acb_poly_set_coeff_si(wide.value(), 3, 1);
            const auto estimate = d::estimate_piecewise_models(wide.value(), 16);
            require(estimate.available && estimate.rings > 0 && estimate.rings < 1000,
                    "the rings of a wide root window still follow its width");
            uint64_t models = 0;
            d::PiecewiseRootStatistics wide_stats;
            require(d::piecewise_root_models(wide.value(), 16, 192, cps_options{}, wide_stats,
                        [&](const auto &) {
                            ++models;
                            return true;
                        }, {}, d::maintained_piecewise_config()),
                    "the models of a wide root window were not constructed");
            require(models == estimate.models, "the estimate and the construction disagree on the rings");
            // The public route: no error, a budget stop or an answer.
            certpolysolve::Polynomial input;
            input.set(0, certpolysolve::Number("-1")).set(1, certpolysolve::Number("1@1073741830")).set(3, certpolysolve::Number("1"));
            certpolysolve::Options query;
            query.method = certpolysolve::Method::piecewise;
            query.goal = certpolysolve::Goal::approximation();
            query.work_budget = 2000;
            query.cell_budget = 65536;
            const auto answer = certpolysolve::solve(input, query);
            require(answer.stop() != certpolysolve::Stop::error && answer.get() != nullptr,
                    "explicit piecewise returned an error on a wide root window");
            const auto termination = cps_result_termination(answer.get());
            require(termination == CPS_SUCCESS || termination == CPS_WORK_LIMIT ||
                        termination == CPS_PRECISION_LIMIT,
                    "explicit piecewise did not end a wide root window on an answer or a budget");
        }
        // Without such a stretch nothing changes: the dense input above has
        // the rings it had (15 at 16 model bits, 1,728 models).
        {
            const auto estimate = d::estimate_piecewise_models(polynomial.value(), 16);
            require(estimate.rings == 15 && estimate.models == 1728, "the rings of a dense input changed");
        }
        std::cout<<"annulus coverage, center uncertainty and original roots passed\n";
    } catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
}
