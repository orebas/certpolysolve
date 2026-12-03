#include "core/cover.hpp"
#include "core/query.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include "methods/piecewise/piecewise_residual_source.hpp"
#include "winding_math.hpp"
#include <iostream>

namespace d = certpolysolve::detail;
using reference::Complex;
using reference::power2;
using reference::require;

namespace {
constexpr slong bits = 256;
d::Coefficient coefficient(const Complex &z) {
    d::Coefficient c;
    c.real = d::Number(z.real.str());
    c.imag = d::Number(z.imag.str());
    return c;
}
d::ComplexBall point(const Complex &z) {
    d::ComplexBall v;
    coefficient(z).enclose(v.value(), bits);
    return v;
}
d::DensePolynomial polynomial(const std::vector<Complex> &roots) {
    d::DensePolynomial p;
    for (const auto &a : reference::from_roots(roots))
        p.coefficients.push_back(coefficient(Complex(2,1) * a));
    return p;
}
d::Root owner(const Complex &z, uint64_t count) {
    d::Root r;
    r.box = point(z);
    r.count = count;
    r.multiplicity = count == 1 ? 1 : 0;
    r.publish(bits);
    return r;
}
std::vector<d::Root> grouped_owners() {
    auto group = owner(Complex(1), 2);
    arb_add_error_2exp_si(acb_realref(group.box.value()), -60);
    group.publish(bits);
    return {group, owner(Complex(-4), 1)};
}
d::DensePolynomial grouped_polynomial() {
    const auto delta = power2(-60);
    return polynomial({Complex(1+3*delta/4), Complex(1+7*delta/8), Complex(-4), Complex(2), Complex(-3)});
}
cps_options approximation() {
    cps_options o;
    o.goal = CPS_ROOT_APPROXIMATION;
    o.bits = 53;
    o.max_work_bits = 1024;
    return o;
}
bool contains(acb_srcptr ball, const Complex &z) {
    const d::Number re(z.real.str()), im(z.imag.str());
    // Every oracle coordinate comes from an ordinary rational, with exponent zero.
    return arb_contains_fmpq(acb_realref(ball), re.significand.value()) &&
           arb_contains_fmpq(acb_imagref(ball), im.significand.value());
}

void grouped_source() {
    auto owners = grouped_owners();
    auto p = grouped_polynomial();
    auto o = approximation();
    require(d::piecewise_residual_owners_meet_goal(owners, 3, bits, o), "two regions account for three roots");
    require(!d::piecewise_residual_owners_meet_goal(owners, 2, bits, o), "wrong held mass");
    auto wide = owners;
    arb_add_error_2exp_si(acb_imagref(wide.front().box.value()), -10);
    wide.front().publish(bits);
    require(!d::piecewise_residual_owners_meet_goal(wide, 3, bits, o), "wide owner passed the requested goal");
    d::PiecewiseResidualSourceWork work;
    auto source = d::make_piecewise_residual_source(p, owners, 2, bits, o, work);
    require(source && source->degree() == 2 && source->terms() == 6, "wrong source or cost degree");
    p.coefficients.clear();
    owners.clear();

    d::ComplexBall value, derivative;
    const auto test = [&](const Complex &z) {
        require(contains(value.value(), (z-Complex(2))*(z+Complex(3))), "missed true monic quotient");
        require(contains(derivative.value(), Complex(2)*z+Complex(1)), "missed true quotient derivative");
    };
    // At four owner radii, the true midpoint-to-root factor ratio is 512/325.
    // This exceeds exp(1/3), the allowance obtained by forgetting the count.
    const Complex near(1+4*power2(-60));
    const auto z = point(near);
    require(source->evaluate(value.value(), derivative.value(), z.value(), bits), "near-owner point failed");
    test(near);
    auto both = value;
    require(source->evaluate_value(value.value(), z.value(), bits) && acb_equal(value.value(), both.value()),
            "value and derivative route disagree on the same point");

    auto disk = point(Complex(6,1));
    arb_add_error_2exp_si(acb_realref(disk.value()), -12);
    arb_add_error_2exp_si(acb_imagref(disk.value()), -13);
    require(source->evaluate(value.value(), derivative.value(), disk.value(), bits), "point box refused");
    for (int x : {-1,1})
        for (int y : {-1,1})
            test(Complex(6+x*power2(-12), 1+y*power2(-13)));
    require(work.owner_visits == 6 && work.source_values == 3, "source work per distinct owner or original read");
    const auto pole = point(Complex(1));
    require(!source->evaluate(value.value(), derivative.value(), pole.value(), bits), "pole met held region");
    require(!source->evaluate_value(value.value(), z.value(), bits-1), "fixed precision ignored");
    o.cancel = [](void *) { return 1; };
    require(!source->evaluate_value(value.value(), z.value(), bits), "cancelled source evaluated");
    require(work.owner_visits == 7 && work.source_values == 3, "a refused source turn was charged incorrectly");
    o.cancel = nullptr;
    require(source->evaluate_value(value.value(), z.value(), bits) && acb_equal(value.value(), both.value()),
            "refused turn changed later original proof");

    p = grouped_polynomial();
    p.coefficients.back().real_radius = d::Number("3");
    p.coefficients.back().imag_radius = d::Number("2");
    owners = grouped_owners();
    work = {};
    auto uncertain_lead = d::make_piecewise_residual_source(p, owners, 2, bits, o, work);
    require(!uncertain_lead->evaluate_value(value.value(), z.value(), bits), "leading ball contains zero");
    require(work.owner_visits == 2 && !work.source_values, "denominator refusal charged a dense evaluation");
}

void starts_and_stops() {
    const auto owners = grouped_owners();
    auto p = grouped_polynomial();
    auto o = approximation();
    d::PiecewiseResidualSourceWork work;
    const auto starts = d::piecewise_residual_starts(p, owners, 2, bits, o, work);
    require(starts.size() == 2 && acb_equal_si(starts[0].value(), -3) && acb_equal_si(starts[1].value(), 2),
            "quadratic corrected starting nodes or order changed");
    require(work.source_values == 2 && work.owner_visits == 12 && !work.small_sweeps,
            "locator must visit each held copy and read the source at each pole");
    struct Stop {
        uint64_t polls = 0, at = UINT64_MAX;
    } stop;
    auto cancellable = o;
    cancellable.cancel = [](void *data) {
        auto &s = *static_cast<Stop *>(data);
        return static_cast<int>(++s.polls >= s.at);
    };
    cancellable.cancel_data = &stop;
    d::PiecewiseResidualSourceWork checkpoint_work;
    require(d::piecewise_residual_starts(p, owners, 2, bits, cancellable, checkpoint_work).size() == 2,
            "uncancelled locator with a checkpoint refused");
    const auto polls = stop.polls;
    stop = {0, polls-1};
    checkpoint_work = {};
    require(d::piecewise_residual_starts(p, owners, 2, bits, cancellable, checkpoint_work).empty() &&
            stop.polls == polls && checkpoint_work.source_values == work.source_values &&
            checkpoint_work.owner_visits == work.owner_visits,
            "late cancellation omitted its final admission check or restarted numerical work");
    stop = {0, polls-1};
    cancellable.cancel = [](void *data) {
        auto &s = *static_cast<Stop *>(data);
        return static_cast<int>(++s.polls == s.at);
    };
    require(d::piecewise_residual_starts(p, owners, 2, bits, cancellable, checkpoint_work).empty() &&
            stop.polls == polls, "interrupted transfer admitted an incomplete set of starting nodes");
    const auto p4 = polynomial({Complex(1), Complex(-8), Complex(-2,1), Complex(3,-1), Complex(5)});
    const std::vector<d::Root> held{owner(Complex(1), 1)};
    work = {};
    auto four = d::piecewise_residual_starts(p4, held, 4, bits, o, work);
    require(four.size() == 4 && work.small_sweeps && work.source_values == 4 && work.owner_visits == 8,
            "small Aberth path or work missing");
    const std::vector<Complex> expected{Complex(-8), Complex(-2,1), Complex(3,-1), Complex(5)};
    for (size_t i = 0; i < four.size(); ++i) {
        auto near = point(expected[i]);
        arb_add_error_2exp_si(acb_realref(near.value()), -35);
        arb_add_error_2exp_si(acb_imagref(near.value()), -35);
        require(acb_is_exact(four[i].value()) && acb_contains(near.value(), four[i].value()),
                "Aberth node was rounded, lost, or permuted");
    }
    // A real unit leading coefficient keeps the double zero exact through
    // moment reconstruction, so interpolation must reject the two equal nodes.
    d::DensePolynomial repeated;
    for (int a : {0,0,-1,1})
        repeated.coefficients.push_back(coefficient(Complex(a)));
    work = {};
    require(d::piecewise_residual_starts(repeated, held, 2, bits, o, work).empty(), "coincident poles passed");
    require(!work.source_values && work.owner_visits == 3, "coincident-pole refusal charged a source read");
    p.coefficients.front().real_radius = d::Number("1/1024");
    work = {};
    require(d::piecewise_residual_starts(p, owners, 2, bits, o, work).empty(), "uncertain locator input passed");
    o.cancel = [](void *) { return 1; };
    require(d::piecewise_residual_starts(p4, held, 4, bits, o, work).empty(), "cancelled locator returned nodes");
    require(!work.owner_visits && !work.source_values && !work.small_sweeps, "cancelled/ineligible locator did work");
}
} // namespace

int main() {
    try {
        grouped_source();
        starts_and_stops();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
