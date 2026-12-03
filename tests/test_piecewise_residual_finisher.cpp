#include "solve/piecewise_residual_finisher.hpp"
#include "methods/piecewise/root_index.hpp"
#include "core/query.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include <iostream>
#include <stdexcept>

using namespace certpolysolve::detail;
namespace {
void require(bool condition, const char *why) {
    if (!condition) throw std::runtime_error(why);
}

cps_options counted_query() {
    cps_options o;
    o.goal = CPS_ROOT_APPROXIMATION;
    o.bits = 53;
    return o;
}

Root exact_box(slong real, slong imag, uint64_t count = 1) {
    Root r;
    arb_set_si(acb_realref(r.box.value()), real);
    arb_set_si(acb_imagref(r.box.value()), imag);
    r.count = count;
    r.multiplicity = count == 1;
    r.publish(384);
    return r;
}

void admission_and_geometry() {
    auto o = counted_query();
    require(piecewise_residual_eligible(o, 4096, 4096 - 26), "last two-log-degree residual was refused");
    require(!piecewise_residual_eligible(o, 4096, 4096 - 27), "exceeded logarithmic degree limit");
    require(!piecewise_residual_eligible(o, 4096, 0) && !piecewise_residual_eligible(o, 4096, 4096),
            "missing whole or empty factor was admitted");
    o.work_units_default = false;
    require(piecewise_residual_eligible(o, 4096, 4095), "setting the work budget disabled the finisher");
    o.work_units_default = true;
    // Since 29 November 2026 any goal a region meets by width and count, any precision, and any cap the source can
    // work under (64 bits); the stages stay inside the cap.
    o.max_work_bits = 64;
    require(piecewise_residual_eligible(o, 4096, 4095), "a 64-bit cap refused the finisher");
    o.max_work_bits = 63;
    require(!piecewise_residual_eligible(o, 4096, 4095), "a cap below the source's 64 bits admitted the finisher");
    o = counted_query();
    for (const uint64_t bits : {uint64_t(10), uint64_t(54), uint64_t(106)}) {
        o.bits = bits;
        require(piecewise_residual_eligible(o, 4096, 4095), "a goal other than 53 bits refused the finisher");
    }
    o = counted_query();
    for (const cps_goal goal : {CPS_ROOT_ACCURACY, CPS_CLUSTER_RADIUS}) {
        o.goal = goal;
        require(piecewise_residual_eligible(o, 4096, 4095), "the accuracy or cluster goal refused the finisher");
    }
    o.goal = CPS_ROOT_ISOLATION;
    require(!piecewise_residual_eligible(o, 4096, 4095), "the isolation goal admitted the finisher");
    o = counted_query();
    o.temporary_bytes = uint64_t(1) << 30;
    o.live_cells = 1024;
    require(piecewise_residual_eligible(o, 4096, 4095), "setting a resource limit disabled the finisher");
    o = counted_query();
    std::vector<Root> held{exact_box(0, 3)};
    RootIndex index;
    index.insert(held[0], 0);
    std::vector<Root> roots{exact_box(0, 3), exact_box(2, 0)};
    require(!piecewise_residual_cover_meets_goal(roots, held, index, o, 2, 384), "reused an existing root");
    roots[0] = roots[1];
    require(!piecewise_residual_cover_meets_goal(roots, held, index, o, 2, 384), "accepted double credit");
    roots = {exact_box(-1, 0, 2)};
    require(piecewise_residual_cover_meets_goal(roots, held, index, o, 2, 384), "lost valid counted geometry");
    require(!piecewise_residual_cover_meets_goal(roots, held, index, o, 3, 384), "accepted a missing copy");
    o.goal = CPS_ROOT_ACCURACY;
    require(!piecewise_residual_cover_meets_goal(roots, held, index, o, 2, 384), "group answered an individual query");
}

void solve_literal_complement() {
    // (X - 3i)(X - 2)(X + 1). Supply only the original count-one proof of 3i.
    DensePolynomial p;
    p.coefficients.resize(4);
    p.coefficients[0].imag = Number("6");
    p.coefficients[1].real = Number("-2");
    p.coefficients[1].imag = Number("3");
    p.coefficients[2].real = Number("-1");
    p.coefficients[2].imag = Number("-3");
    p.coefficients[3].real = Number("1");
    std::vector<Root> held{exact_box(0, 3)};
    RootIndex index;
    index.insert(held[0], 0);
    auto o = counted_query();
    const auto unpaid = finish_piecewise_residual(p, held, index, o, 1, 31);
    require(!unpaid.units && unpaid.additions.empty(), "insufficient acquisition credit was spent");
    const auto below_first = finish_piecewise_residual(p, held, index, o, 1, 79);
    require(!below_first.units && !below_first.original_values && below_first.additions.empty(),
            "a balance below the cost of the first certificate bought starts");
    const auto at_first = finish_piecewise_residual(p, held, index, o, 1, 80);
    require(at_first.units == 5 && at_first.highest == 384 && at_first.additions.size() == 2,
            "the five-unit allowance did not buy a possible first certificate");
    require(held[0].realness == CPS_REAL_UNKNOWN, "an incomplete offer changed an earlier fact");
    const auto complete = finish_piecewise_residual(p, held, index, o, 1, 16000);
    require(complete.additions.size() == 2 && complete.units > 2 && complete.units <= 1000 &&
            complete.metadata_visits == 3 && complete.work.evaluations && !complete.cancelled_after_count,
            "small complement did not finish its two proved singletons within budget");
    require(complete.original_values >= 2 && complete.owner_visits >= complete.original_values,
            "original-source reads or visits to the held 3i box were lost");
    require(held[0].realness == CPS_NONREAL && contains_rectangle(held[0], exact_box(0, 3)) &&
            contains_rectangle(exact_box(0, 3), held[0]), "earlier original singleton or its realness changed");
    for (slong root : {-1, 2}) {
        unsigned hits = 0;
        for (const auto &r : complete.additions) {
            require(r.count == 1 && r.multiplicity == 1 && meets_goal(r, o, 384), "invalid public singleton");
            hits += contains_rectangle(r, exact_box(root, 0));
        }
        require(hits == 1, "the known original root is missing or covered twice");
    }
    // A regular options cancellation callback observes the earlier owner's
    // newly proved off-axis fact. Cancellation after the full count must keep
    // the certified residual cover and the original endpoint ledger.
    held[0].realness = CPS_REAL_UNKNOWN;
    auto interrupted = o;
    interrupted.cancel_data = &held[0];
    interrupted.cancel = [](void *context) -> int {
        return static_cast<Root *>(context)->realness == CPS_NONREAL;
    };
    const auto stopped = finish_piecewise_residual(p, held, index, interrupted, 1, 16000);
    require(stopped.cancelled_after_count && stopped.additions.size() == 2 && stopped.metadata_visits == 1,
            "post-count cancellation discarded the certified cover or walked past its checkpoint");
    for (size_t i = 0; i < stopped.additions.size(); ++i) {
        const auto &a = complete.additions[i], &b = stopped.additions[i];
        require(a.count == b.count && a.multiplicity == b.multiplicity &&
                contains_rectangle(a, b) && contains_rectangle(b, a), "cancelled result rewrote a proved root");
    }
    o.work_units_default = false;
    auto limited = o;
    limited.work_units = 16004;
    require(!finish_piecewise_residual(p, held, index, limited, 1, 16000).units,
            "a short explicit balance bought an unusable proposal");
    const auto explicit_solve = finish_piecewise_residual(p, held, index, o, 1, 16000);
    require(explicit_solve.units == complete.units && explicit_solve.additions.size() == complete.additions.size() &&
            explicit_solve.original_values == complete.original_values && explicit_solve.owner_visits == complete.owner_visits,
            "setting the same work allowance changed the small-factor solve");
    o.work_units_default = true;
    o.cancel_flag = std::make_shared<std::atomic<bool>>(true);
    require(!finish_piecewise_residual(p, held, index, o, 1, 16000).units, "cancelled query entered the trial");
}

void solve_real_complement() {
    // (X^2 + 9) (X - 2) (X + 1) (X^2 - 2 X + 5), real coefficients. Supply the pair +-3i: the missing factor has
    // two real roots and the pair 1 +- 2i, and all four come back as separate regions, both of the pair included.
    DensePolynomial p;
    for (const char *c : {"-90", "-9", "35", "-28", "14", "-3", "1"}) p.coefficients.emplace_back().real = Number(c);
    std::vector<Root> held{exact_box(0, 3), exact_box(0, -3)};
    RootIndex index;
    for (size_t i = 0; i < held.size(); ++i) index.insert(held[i], i);
    const auto o = counted_query();
    const auto complete = finish_piecewise_residual(p, held, index, o, 2, 16000);
    require(complete.additions.size() == 4 && !complete.cancelled_after_count, "the real complement was not finished");
    for (const auto &[real, imag] : std::vector<std::pair<slong, slong>>{{2, 0}, {-1, 0}, {1, 2}, {1, -2}}) {
        unsigned hits = 0;
        for (const auto &r : complete.additions) {
            require(r.count == 1 && r.multiplicity == 1 && meets_goal(r, o, 384), "invalid public singleton");
            if (!contains_rectangle(r, exact_box(real, imag))) continue;
            ++hits;
            // A region off the axis is proved nonreal here; a real root's label waits for the complete cover.
            require(r.realness == (imag ? CPS_NONREAL : CPS_REAL_UNKNOWN), "a root of the real complement has the wrong label");
        }
        require(hits == 1, "a known root of the real complement is missing or covered twice");
    }
}

Number perturbed_integer(slong whole, slong numerator) {
    // The exact number whole + numerator·2⁻¹⁶⁰.
    Number result;
    auto m = fmpq_numref(result.significand.value());
    fmpz_set_si(m, whole);
    fmpz_mul_2exp(m, m, 160);
    fmpz_add_si(m, m, numerator);
    fmpz_set_si(result.exponent.value(), -160);
    return result;
}

void unresolved_pair() {
    // (X − 3i) ((X − 1)² − 2⁻¹⁶⁰). Both distinct roots round to 1 in
    // binary64. The corrected locator refuses before any source call here.
    DensePolynomial p;
    p.coefficients.resize(4);
    p.coefficients[0].imag = perturbed_integer(-3, 3);
    p.coefficients[1].real = perturbed_integer(1, -1);
    p.coefficients[1].imag = Number("6");
    p.coefficients[2].real = Number("-2");
    p.coefficients[2].imag = Number("-3");
    p.coefficients[3].real = Number("1");
    std::vector<Root> held{exact_box(0, 3)};
    RootIndex index;
    index.insert(held[0], 0);
    const auto r = finish_piecewise_residual(p, held, index, counted_query(), 1, 16000);
    require(r.additions.empty() && !r.metadata_visits && !r.work.evaluations && !r.original_values &&
            r.owner_visits > 0 && r.highest == 768 &&
            r.units == 4 && held[0].realness == CPS_REAL_UNKNOWN, "refused locators lost evidence or mischarged work");
}
} // namespace

int main() {
    try {
        admission_and_geometry();
        solve_literal_complement();
        solve_real_complement();
        unresolved_pair();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
