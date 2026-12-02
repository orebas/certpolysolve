#include "certify/count_closed_cover.hpp"
#include "certify/power_cover.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "solve/complex_query.hpp"
#include "solve/prepared_piecewise.hpp"
#include "solve/query_execution.hpp"
#include "solve/solve_state.hpp"
#include <iostream>
#include <type_traits>

namespace d = certpolysolve::detail;
using namespace reference;

namespace {
bool probe = false;
Rational endpoint(const d::Endpoint &e) {
    return reference::endpoint(certpolysolve::Dyadic{e.mantissa_text(), e.exponent_text()});
}
void verify(const cps_result &result, const std::vector<Complex> &known) {
    std::vector<Rectangle> boxes;
    uint64_t total = 0;
    for (const auto &root : result.roots) {
        Rectangle box{endpoint(root.endpoints[0]), endpoint(root.endpoints[1]), endpoint(root.endpoints[2]),
                      endpoint(root.endpoints[3]), root.count};
        boxes.push_back(box);
        uint64_t count = 0;
        const Complex *first = nullptr;
        for (const auto &z : known) {
            if (!(box.real_lower <= z.real && z.real <= box.real_upper && box.imag_lower <= z.imag &&
                  z.imag <= box.imag_upper))
                continue;
            ++count;
            if (root.multiplicity && first)
                require(z.real == first->real && z.imag == first->imag, "false distinct-root multiplicity");
            first = &z;
            if (root.realness == CPS_REAL)
                require(z.imag == 0, "false realness");
            if (root.realness == CPS_NONREAL)
                require(z.imag != 0, "false nonrealness");
            if (result.goal_met && result.goal == CPS_ROOT_APPROXIMATION) {
                // All integration fixtures request at least 16 bits. This
                // independent rational check is deliberately conservative.
                const Rational x = (box.real_lower + box.real_upper) / 2 - z.real;
                const Rational y = (box.imag_lower + box.imag_upper) / 2 - z.imag;
                require((x * x + y * y) * power2(32) <= z.real * z.real + z.imag * z.imag,
                        "returned approximation has fewer than 16 correct bits");
            }
        }
        require(count == root.count, "count on original planted source is wrong");
        if (root.multiplicity)
            require(count == root.multiplicity, "multiplicity does not exhaust its region");
        total += count;
    }
    check_disjoint(boxes);
    if (result.complete)
        require(total == known.size(), "complete cover lost roots");
}
d::DensePolynomial polynomial(const std::vector<Complex> &known) {
    const auto p = reference::input(from_roots(known));
    return d::dense(*p.get());
}
cps_options options() {
    cps_options o;
    o.goal = CPS_ROOT_APPROXIMATION;
    o.bits = 53;
    o.max_work_bits = 512;
    o.work_units = 10000;
    o.work_units_default = false;
    return o;
}
void same_numerical_work(const cps_result &a, const cps_result &b) {
    require(a.statistics.precision_attempts == b.statistics.precision_attempts &&
                a.statistics.isolation_passes == b.statistics.isolation_passes &&
                a.statistics.exact_factors == b.statistics.exact_factors,
            "preparation/precision work changed");
    // First five fields in each published counter list are durations. Every
    // non-time engine counter is compared, not just evaluation_terms.
    for (size_t i = 5; i < std::size(d::statistics::search_fields); ++i) {
        const auto field = d::statistics::search_fields[i];
        require(a.statistics_v2.*field == b.statistics_v2.*field, "search work changed");
    }
    for (size_t i = 5; i < std::size(d::statistics::candidate_fields); ++i) {
        const auto field = d::statistics::candidate_fields[i];
        require(a.statistics_v3.*field == b.statistics_v3.*field, "candidate work changed");
    }
    require(a.progress.work_units_this_call == b.progress.work_units_this_call, "controller budget changed");
}
void same_roots(const std::vector<d::Root> &a, const std::vector<d::Root> &b) {
    require(a.size() == b.size(), "ordinary successful cover changed size");
    for (size_t i = 0; i < a.size(); ++i) {
        require(a[i].count == b[i].count && a[i].multiplicity == b[i].multiplicity && a[i].realness == b[i].realness &&
                    a[i].certificate == b[i].certificate && acb_equal(a[i].box.value(), b[i].box.value()),
                "ordinary successful proof changed");
        for (size_t j = 0; j < 4; ++j)
            require(arf_equal(a[i].endpoints[j].value(), b[i].endpoints[j].value()), "ordinary endpoint changed");
    }
}
void same_snapshots(const std::vector<d::NumericalSnapshot> &a, const std::vector<d::NumericalSnapshot> &b) {
    require(a.size() == b.size(), "numerical snapshot count changed");
    const auto balls = [](const auto &x, const auto &y) {
        require(x.size() == y.size(), "snapshot array size changed");
        for (size_t j = 0; j < x.size(); ++j)
            require(acb_equal(x[j].value(), y[j].value()), "seed/node/residue changed");
    };
    for (size_t i = 0; i < a.size(); ++i) {
        const auto &x = a[i], &y = b[i];
        require(std::tie(x.stage, x.factor, x.power, x.multiplicity, x.revision, x.source_precision, x.zero_count) ==
                    std::tie(y.stage, y.factor, y.power, y.multiplicity, y.revision, y.source_precision, y.zero_count),
                "numerical route metadata changed");
        require(fmpq_equal(x.offset.real.value(), y.offset.real.value()) &&
                    fmpq_equal(x.offset.imag.value(), y.offset.imag.value()) &&
                    x.coordinate_precision == y.coordinate_precision && x.inactive == y.inactive &&
                    x.counts == y.counts,
                "precision/active mask/coordinate map changed");
        balls(x.points, y.points);
        balls(x.nodes, y.nodes);
        balls(x.residues, y.residues);
    }
}
struct Pair {
    cps_result cold, passive;
    d::CertificateHandoffStatistics statistics;
    size_t snapshots;
};
Pair paired(const d::DensePolynomial &input, d::CertifiedHandoff &&handoff, const cps_options &o,
            d::EnginePolicy policy = d::maintained_method_policy(CPS_METHOD_SECULAR)) {
    std::vector<d::NumericalSnapshot> a, b;
    policy.snapshot = [&](d::NumericalSnapshot s) { a.push_back(std::move(s)); };
    d::SolveState cold(input, policy);
    auto baseline = cold.advance(&o);
    policy.snapshot = [&](d::NumericalSnapshot s) { b.push_back(std::move(s)); };
    d::SolveState passive(std::move(handoff), policy);
    auto answer = passive.advance(&o);
    same_numerical_work(baseline, answer);
    same_snapshots(a, b);
    if (baseline.goal_met) {
        require(answer.goal_met && answer.termination == baseline.termination, "successful cold result was lost");
        same_roots(baseline.roots, answer.roots);
    }
    const auto statistics = passive.certificate_handoff_statistics();
    // A consumed old snapshot cannot be queried again. The driver's explicit
    // one-shot contract must reject it, rather than vacuously certify no roots.
    bool rejected = false;
    try {
        auto tighter = o;
        tighter.bits += 1;
        (void)passive.advance(&tighter);
    } catch (const std::logic_error &) {
        rejected = true;
    }
    require(rejected, "one-shot state accepted a second advance after publication");
    if (probe)
        std::cout << "paired bits=" << o.bits << " work=" << o.work_units << " cold-goal=" << baseline.goal_met
                  << " passive-goal=" << answer.goal_met << " cold-regions=" << baseline.roots.size()
                  << " passive-regions=" << answer.roots.size()
                  << " identical-terms=" << answer.statistics_v3.evaluation_terms << " snapshots=" << a.size() << ' '
                  << answer.diagnostics << '\n';
    return {std::move(baseline), std::move(answer), statistics, a.size()};
}
d::Root rectangle(slong x, slong y, ulong rx, ulong ry, uint64_t count, uint64_t multiplicity = 0) {
    d::Root r;
    acb_set_si_si(r.box.value(), x, y);
    mag_set_ui(arb_radref(acb_realref(r.box.value())), rx);
    mag_set_ui(arb_radref(acb_imagref(r.box.value())), ry);
    r.count = count;
    r.multiplicity = multiplicity;
    r.certificate = "independent planted root evidence";
    r.publish(128);
    return r;
}
void whole_cover_goal_guard() {
    const auto o = options();
    const auto around = [](slong x, slong radius_exponent) {
        auto root = rectangle(x, 0, 0, 0, 1, 1);
        arb_add_error_2exp_si(acb_realref(root.box.value()), radius_exponent);
        arb_add_error_2exp_si(acb_imagref(root.box.value()), radius_exponent);
        root.publish(128);
        return root;
    };
    const std::vector<d::Root> current{around(1, -80), rectangle(3, 0, 1, 1, 2)};
    const std::vector<d::Root> older{around(1, -8), around(2, -8), around(3, -8)};
    cps_result checked;
    checked.complete = true;
    checked.roots = current;
    verify(checked, {{1}, {2}, {3}});
    checked.roots = older;
    verify(checked, {{1}, {2}, {3}});
    require(d::prefer_cover(older, current, 128) && d::meets_goal(current[0], o, 128) &&
                !d::meets_goal(older[0], o, 128),
            "adversarial cover no longer prefers old structure while losing new accuracy");
    require(!d::preserves_goal_regions(older, true, current, o, 128),
            "whole old cover discarded an attained current goal");
    const std::vector<d::Root> accurate{around(1, -80), around(2, -80), around(3, -80)};
    require(d::preserves_goal_regions(accurate, true, current, o, 128), "complete goal-met old cover was refused");
    const std::vector<d::Root> partial{accurate[1], accurate[2]};
    require(!d::preserves_goal_regions(partial, false, current, o, 128),
            "accurate partial cover silently discarded another attained root");
    require(d::preserves_goal_regions(older, true, {rectangle(2, 0, 2, 1, 3)}, o, 128),
            "old cover could not improve a wholly unresolved answer");
}
void geometry_controls() {
    auto o = options();
    std::vector<d::Root> base{rectangle(2, 0, 2, 1, 3)};
    std::vector<d::RootCountLowerBound> lower;
    for (slong x : {1, 2, 3})
        lower.push_back({rectangle(x, 0, 0, 0, 1, 1)});
    d::CountClosureWork work;
    auto result = d::close_counted_components(base, lower, 128, o, work);
    require(result && result->size() == 3 && work.closed_components == 1, "full count closure failed");
    cps_result answer;
    answer.roots = *result;
    answer.complete = true;
    verify(answer, {{1}, {2}, {3}});
    lower.pop_back();
    work = {};
    require(!d::close_counted_components(base, lower, 128, o, work) && work.unclosed_components == 1,
            "partial count erased a coarse obligation");
    lower.push_back(lower.front());
    work = {};
    require(!d::close_counted_components(base, lower, 128, o, work), "overlapping proofs were counted twice");
    lower.back() = {rectangle(5, 0, 0, 0, 1, 1)};
    work = {};
    require(!d::close_counted_components(base, lower, 128, o, work), "outside root closed the wrong component");
    // A cluster proof can close a count but cannot meet individual accuracy or
    // isolation. The exact rational roots are much closer than 53-bit error.
    auto cluster = rectangle(1, 0, 0, 0, 2);
    arb_add_error_2exp_si(acb_realref(cluster.box.value()), -78);
    arb_add_error_2exp_si(acb_imagref(cluster.box.value()), -78);
    cluster.publish(128);
    lower = {{cluster}, {rectangle(3, 0, 0, 0, 1, 1)}};
    work = {};
    result = d::close_counted_components(base, lower, 128, o, work);
    require(result && result->size() == 2, "cluster lower bound failed count closure");
    answer.roots = *result;
    verify(answer, {{1}, {Rational(1) + power2(-80)}, {3}});
    o.goal = CPS_ROOT_ISOLATION;
    require(!d::meets_goal(result->front(), o, 128), "counted cluster became an isolated root");
    o.goal = CPS_ROOT_ACCURACY;
    require(!d::meets_goal(result->front(), o, 128), "counted cluster became individual accuracy");
    // Point/edge cases, identical x events, permutations and many components.
    base.clear();
    lower.clear();
    std::vector<Complex> known;
    for (slong i = 0; i < 64; ++i) {
        const slong x = 10 * (i % 8), y = 10 * (i / 8);
        base.push_back(rectangle(x, y, 2, 1, 2));
        for (slong shift : {-1, 1}) {
            lower.push_back({rectangle(x + shift, y, 0, 0, 1, 1)});
            known.emplace_back(x + shift, y);
        }
    }
    for (int turn = 0; turn < 3; ++turn) {
        std::rotate(base.begin(), base.begin() + 17, base.end());
        std::rotate(lower.begin(), lower.begin() + 31, lower.end());
        work = {};
        result = d::close_counted_components(base, lower, 128, o, work);
        require(result && work.closed_components == 64 && work.reused_regions == 128,
                "sweep association changed under permutation");
        answer.roots = *result;
        verify(answer, known);
    }
    struct Polls {
        unsigned calls = 0;
        static int poll(void *p) { return ++static_cast<Polls *>(p)->calls >= 10; }
    } polls;
    o.cancel = Polls::poll;
    o.cancel_data = &polls;
    work = {};
    require(!d::close_counted_components(base, lower, 128, o, work) && work.cancelled,
            "cancelled publication committed a cover");
    require(base.size() == 64 && base.front().count == 2, "cancelled closure mutated the input cover");
    // Stored compact exponents are compared, never expanded into rationals.
    o.cancel = nullptr;
    o.cancel_data = nullptr;
    d::Root enormous;
    d::Integer exponent;
    fmpz_set_str(exponent.value(), "1000000000000", 10);
    arf_one(arb_midref(acb_realref(enormous.box.value())));
    arf_mul_2exp_fmpz(arb_midref(acb_realref(enormous.box.value())), arb_midref(acb_realref(enormous.box.value())),
                      exponent.value());
    enormous.count = enormous.multiplicity = 1;
    enormous.publish(128);
    base = {enormous};
    lower = {{enormous}};
    work = {};
    result = d::close_counted_components(base, lower, 128, o, work);
    require(result && arf_equal(result->front().endpoints[0].value(), enormous.endpoints[0].value()),
            "compact exponent was expanded or changed in publication");
}
void lifted_lower_bounds() {
    // q has the exact roots 2i and 3-4i. The roots of x^3 q(x^2)^2
    // are 0 (three times), ±(1+i) and ±(2-i) (each twice).
    const std::vector<d::Root> reduced{rectangle(0, 2, 0, 0, 1, 1), rectangle(3, -4, 0, 0, 1, 1)};
    std::vector<d::Root> mapped;
    require(d::lift_power_cover(mapped, reduced, 2, 128), "power lower-bound construction failed");
    std::vector<d::RootCountLowerBound> lower;
    auto zero = rectangle(0, 0, 0, 0, 3, 3);
    zero.realness = CPS_REAL;
    lower.push_back({zero});
    for (auto &r : mapped) {
        r.count *= 2;
        r.multiplicity *= 2;
        lower.push_back({std::move(r)});
    }
    std::vector<Complex> known(3, Complex(0));
    for (const auto &z : {Complex(1, 1), Complex(-1, -1), Complex(2, -1), Complex(-2, 1)})
        for (int i = 0; i < 2; ++i)
            known.push_back(z);
    std::vector<d::Root> base{rectangle(0, 0, 10, 10, 11)};
    d::CountClosureWork work;
    auto result = d::close_counted_components(base, lower, 128, options(), work);
    require(result && work.reused_regions == 5, "lifted multiplicities failed original-source closure");
    cps_result answer;
    answer.complete = true;
    answer.roots = *result;
    verify(answer, known);
    lower.pop_back();
    work = {};
    require(!d::close_counted_components(base, lower, 128, options(), work),
            "partial power images claimed complete coverage");
    const std::vector<d::Root> crosses_zero{rectangle(0, 0, 1, 1, 1)};
    require(!d::lift_power_cover(mapped, crosses_zero, 2, 128), "zero-crossing power branch was accepted");
}
std::vector<Complex> partial_fixture(bool gaussian) {
    std::vector<Complex> known;
    for (int i = 0; i < 20; ++i)
        known.emplace_back(Rational(i - 10) / 7, gaussian ? Rational(i % 3 - 1) / 5 : Rational(0));
    known.emplace_back(Rational(13) / 11, gaussian ? Rational(2) / 5 : Rational(0));
    known.emplace_back(Rational(13) / 11 + power2(-70), gaussian ? Rational(2) / 5 : Rational(0));
    return known;
}
void partial_and_stops(bool gaussian, uint64_t work, bool cancelled = false, uint64_t bits = 53) {
    const auto known = partial_fixture(gaussian);
    const auto input = polynomial(known);
    auto config = d::maintained_piecewise_config();
    config.regime_exit = false;
    d::PreparedPiecewiseState pw(input, config);
    auto o = options();
    o.work_units = 1;
    cps_result previous;
    for (unsigned step = 0; step < 500; ++step) {
        previous = pw.advance(o);
        if (pw.statistics().final_accurate_count >= 5)
            break;
        require(previous.progress.work_units_this_call, "partial fixture stalled");
    }
    require(pw.statistics().final_accurate_count >= 5 && !previous.goal_met, "fixture lost its partial prefix");
    verify(previous, known);
    o.work_units = work;
    o.bits = bits;
    if (cancelled)
        o.cancel = [](void *) { return 1; };
    auto pair = paired(input, std::move(pw).release_handoff(), o);
    verify(pair.cold, known);
    verify(pair.passive, known);
    if (work == 10000)
        require(pair.cold.goal_met && pair.snapshots, "full numerical-route control did not finish");
    if (work == 10000 && bits > 53)
        require(pair.snapshots > 1, "tight-goal control did not exercise numerical packets");
    if (!work || cancelled)
        require(!pair.statistics.publication.mapped_regions, "zero work/cancellation started a new proof map");
    if (cancelled)
        require(pair.passive.termination == CPS_CANCELLED && !pair.passive.goal_met,
                "retaining old coverage defeated cancellation");
}
void check_direct_source_closure(const d::DensePolynomial &input, const std::vector<Complex> &known,
                                 const cps_options &old_query, const cps_options &query, const Pair &pair) {
    // Recreate the same direct leaf's five source proofs before the producer's
    // axis projection. The cold global publication is a valid coarse parent.
    d::PiecewiseRootState leaf(input, d::maintained_piecewise_config());
    require(leaf.advance(old_query).goal_met, "direct source inventory was incomplete");
    std::vector<d::RootCountLowerBound> lower;
    for (auto &root : leaf.retained_certificates())
        lower.push_back({std::move(root)});
    d::CountClosureWork work;
    auto closed = d::close_counted_components(pair.cold.roots, lower, 128, query, work);
    require(closed && work.closed_components == 1 && work.reused_regions == known.size(),
            "coarse original parent did not close with every direct source proof");
    d::prove_real_by_reflection(*closed, 128, true);
    auto published = pair.passive.roots;
    d::sort_roots(*closed);
    d::sort_roots(published);
    require(published.size() == closed->size(), "stopped handoff lost certified singleton regions");
    for (size_t i = 0; i < published.size(); ++i)
        for (size_t j = 0; j < 4; ++j)
            require(arf_equal(published[i].endpoints[j].value(), (*closed)[i].endpoints[j].value()),
                    "stopped handoff changed an exact retained source endpoint");
    cps_result result;
    result.complete = true;
    result.roots = std::move(*closed);
    verify(result, known);
}
void older_goal_and_mapping(bool powers, uint64_t bytes = UINT64_MAX, uint64_t cells = UINT64_MAX,
                            uint64_t exact_operations = UINT64_MAX, bool absolute_boundary = false) {
    std::vector<Complex> known;
    if (powers) {
        known.assign(3, Complex(0));
        for (int n : {-5, -2, -1, 1, 2, 5})
            for (int k = 0; k < 2; ++k)
                known.emplace_back(Rational(n) / 3);
    } else
        known = {{Rational(-5) / 7}, {Rational(-2) / 3}, {Rational(1) / 3}, {Rational(4) / 7}, {Rational(7) / 5}};
    const auto input = polynomial(known);
    d::PreparedPiecewiseState pw(input);
    auto o = options();
    o.bits = 16;
    const auto old_query = o;
    const auto old = pw.advance(o);
    require(old.goal_met, "old goal fixture failed");
    verify(old, known);
    // Two bounded advances and an intervening cancellation at a tighter goal
    // exercise the reusable producer's retained store before its one-shot handoff.
    o.goal = CPS_ROOT_ACCURACY;
    o.bits = 200;
    o.work_units = 1;
    const auto finite1 = pw.advance(o);
    verify(finite1, known);
    auto stop = o;
    stop.cancel = [](void *) { return 1; };
    const auto cancelled = pw.advance(stop);
    verify(cancelled, known);
    require(cancelled.termination == CPS_CANCELLED && !cancelled.goal_met, "producer cancellation changed the goal");
    const auto finite2 = pw.advance(o);
    verify(finite2, known);
    require(!finite2.goal_met, "old certificates unexpectedly met the tighter goal");
    o.work_units = 2;
    o.temporary_bytes = bytes;
    o.live_cells = cells;
    o.exact_operations = exact_operations;
    // The largest original real radius is 751619278 × 2^-50. Republishing
    // its containing Arb ball raises it by 2^-50. Their exact midpoint
    // distinguishes a certified absolute goal even at 200 relative bits.
    const Rational midpoint = Rational(1503238557) / 2251799813685248LL;
    if (absolute_boundary)
        o.absolute_tolerance = d::Number(midpoint.str());
    // Distinct global factor preparation must remain irrelevant to the proof
    // layer, which uses the producer's maps only in original coordinates.
    auto policy = d::maintained_method_policy(CPS_METHOD_SECULAR);
    if (powers)
        policy.backend = false;
    auto pair = paired(input, std::move(pw).release_handoff(), o, policy);
    verify(pair.cold, known);
    verify(pair.passive, known);
    const auto &s = pair.statistics.publication;
    if (absolute_boundary) {
        require(!pair.cold.goal_met && pair.passive.complete && pair.passive.goal_met &&
                    pair.passive.termination == CPS_SUCCESS && pair.passive.roots.size() == known.size(),
                "outward republication lost the two-unit absolute goal");
        d::publish_text(pair.passive);
        for (size_t i = 0; i < pair.passive.roots.size(); ++i) {
            double x = 0, y = 0;
            require(cps_result_get_approximation(&pair.passive, i, &x, &y) == CPS_OK && y == 0,
                    "retained simple real root lost its scalar getter");
            const auto &root = pair.passive.roots[i];
            const auto lo = endpoint(root.endpoints[0]), hi = endpoint(root.endpoints[1]);
            require(std::any_of(known.begin(), known.end(), [&](const Complex &z) {
                        return lo <= z.real && z.real <= hi && abs(Rational(x) - z.real) <= midpoint;
                    }), "scalar answer missed its original root or its absolute budget");
        }
        return;
    }
    if (!bytes || !cells)
        require(s.storage_refused && !s.mapped_regions, "publication ignored finite storage/cell admission");
    else {
        require(s.mapped_regions && (s.previous_retained || s.closed_components),
                "old evidence was unavailable at a stop");
        if (powers)
            require(s.power_images, "factored power control did not exercise original-coordinate lifting");
        else {
            require(pair.passive.roots.size() == known.size() &&
                        pair.passive.roots.size() > pair.cold.roots.size(),
                    "retained old proofs did not improve stopped coverage");
            if (exact_operations == UINT64_MAX)
                check_direct_source_closure(input, known, old_query, o, pair);
        }
    }
    require(!pair.passive.goal_met, "loose old proofs falsely met 200-bit individual accuracy");
    if (powers)
        require(std::all_of(pair.passive.roots.begin(), pair.passive.roots.end(),
                            [](const d::Root &root) { return root.realness == CPS_REAL; }),
                "source power/multiplicity mapping lost proved realness");
}
void cancellation_during_publication() {
    const std::vector<Complex> known{
        {Rational(-5) / 7}, {Rational(-2) / 3}, {Rational(1) / 3}, {Rational(4) / 7}, {Rational(7) / 5}};
    const auto input = polynomial(known);
    d::PreparedPiecewiseState pw(input);
    auto o = options();
    o.bits = 16;
    require(pw.advance(o).goal_met, "publication-cancellation fixture failed");
    o.bits = 200;
    o.work_units = 1;
    require(!pw.advance(o).goal_met, "publication-cancellation fixture did not retain older proofs");
    struct Polls {
        uint64_t count = 0, limit = UINT64_MAX;
        static int poll(void *p) {
            auto &s = *static_cast<Polls *>(p);
            return ++s.count >= s.limit;
        }
    } polls;
    o.work_units = 2;
    o.cancel = Polls::poll;
    o.cancel_data = &polls;
    auto policy = d::maintained_method_policy(CPS_METHOD_SECULAR);
    d::SolveState cold(input, policy);
    const auto baseline = cold.advance(&o);
    polls.limit = polls.count + 25;
    polls.count = 0;
    d::SolveState passive(std::move(pw).release_handoff(), policy);
    const auto answer = passive.advance(&o);
    same_numerical_work(baseline, answer);
    verify(answer, known);
    const auto &s = passive.certificate_handoff_statistics().publication;
    require(s.cancelled && s.endpoint_comparisons && !s.closed_components && answer.termination == CPS_CANCELLED &&
                !answer.goal_met,
            "callback cancellation inside publication committed a new proof or vanished");
}
void zero_and_real_domain() {
    const std::vector<Complex> zeros(6, Complex(0));
    const auto input = polynomial(zeros);
    d::PreparedPiecewiseState pw(input);
    auto o = options();
    require(pw.advance(o).goal_met, "monomial piecewise fixture failed");
    o.work_units = 0;
    auto pair = paired(input, std::move(pw).release_handoff(), o);
    verify(pair.passive, zeros);
    require(pair.passive.complete && pair.passive.goal_met && !pair.statistics.publication.mapped_regions,
            "exact old zero proof needed a new numerical factor");
    const std::vector<Complex> known{{Rational(-5) / 7}, {Rational(1) / 3}, {Rational(7) / 5}};
    const auto real = polynomial(known);
    d::PreparedPiecewiseState real_pw(real);
    o = options();
    // This forced piecewise call can exit its regime with only a coarse
    // complex cover. The real-only route must ignore that layer either way.
    require(real_pw.advance(o).complete, "real-domain fixture lacks complex coverage");
    o.real_only = true;
    auto restricted = paired(real, std::move(real_pw).release_handoff(), o);
    same_roots(restricted.cold.roots, restricted.passive.roots);
    require(!restricted.statistics.publication.previous_retained && !restricted.statistics.publication.mapped_regions,
            "complex proof layer silently changed the real-only route");
}
void natural_control(size_t degree, uint64_t bits) {
    d::DensePolynomial input;
    input.coefficients.resize(degree + 1);
    uint64_t state = 20261125;
    for (size_t i = 0; i < degree; ++i) {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        fmpq_set_si(input.coefficients[i].real.significand.value(), static_cast<long>(state % 61) - 30, 1);
    }
    fmpq_one(input.coefficients.back().real.significand.value());
    auto o = options();
    o.method = CPS_METHOD_PIECEWISE;
    o.bits = bits;
    o.max_work_bits = 256;
    d::QueryInput a(input), b(input);
    d::ComplexQueryState cold(a, false), passive(b, true);
    const auto baseline = cold.advance(o, degree), answer = passive.advance(o, degree);
    require(baseline.goal_met && answer.goal_met, "natural whole-query control lost completion");
    same_numerical_work(baseline, answer);
    same_roots(baseline.roots, answer.roots);
    if (probe)
        std::cout << "natural degree=" << degree << " bits=" << bits
                  << " identical-whole-terms=" << answer.statistics_v3.evaluation_terms << ' ' << answer.diagnostics
                  << '\n';
}
void stopped_whole_query() {
    // A fixed exact input with twenty separated roots and a pair 2^-70 apart.
    // The maintained piecewise regime exit occurs before the caller's work
    // limit; the global continuation then stops during its preparation.
    const auto known = partial_fixture(false);
    const auto input = polynomial(known);
    auto a = options();
    a.method = CPS_METHOD_PIECEWISE;
    a.max_work_bits = 192;
    a.work_units = 42;
    auto b = a;
    d::QueryInput x(input), y(input);
    d::ComplexQueryState cold(x, false), passive(y, true);
    const auto before = cold.advance(a, known.size());
    const auto after = passive.advance(b, known.size());
    same_numerical_work(before, after);
    verify(before, known);
    verify(after, known);
    require(before.handoff == CPS_HANDOFF_REGIME_EXIT && after.handoff == before.handoff &&
                before.termination == CPS_WORK_LIMIT && after.termination == before.termination &&
                !before.goal_met && !after.goal_met && before.complete && after.complete,
            "whole-query stop no longer exercises the natural piecewise handoff");
    require(d::prefer_cover(after.roots, before.roots, 192),
            "proof preservation did not improve the stopped whole-query cover");
    // The public C call must select the enabled path too; internal paired
    // states alone would not establish a caller-visible improvement.
    const auto public_input = reference::input(from_roots(known));
    cps_result *published = nullptr;
    const auto status = cps_solve(public_input.get(), &a, &published);
    std::unique_ptr<cps_result, decltype(&cps_result_destroy)> owner(published, cps_result_destroy);
    require(status == CPS_OK && published, "public stopped query failed to return an answer");
    verify(*published, known);
    same_numerical_work(after, *published);
    same_roots(after.roots, published->roots);
    require(published->termination == after.termination && !published->goal_met && published->complete,
            "public publication changed the stopped-query contract");
    if (probe)
        std::cout << "stopped-whole-query degree=" << known.size()
                  << " cold-regions=" << before.roots.size() << " passive-regions=" << after.roots.size()
                  << " identical-terms=" << after.statistics_v3.evaluation_terms << ' '
                  << after.diagnostics << '\n';
}
} // namespace
int main(int argc, char **) {
    certpolysolve::ThreadScope lifetime;
    try {
        static_assert(!std::is_default_constructible_v<d::CertifiedHandoff>);
        probe = argc > 1;
        whole_cover_goal_guard();
        geometry_controls();
        lifted_lower_bounds();
        partial_and_stops(false, 10000);
        partial_and_stops(true, 10000);
        partial_and_stops(false, 10000, false, 100);
        partial_and_stops(true, 10000, false, 100);
        partial_and_stops(false, 2);
        partial_and_stops(true, 2);
        partial_and_stops(false, 4, false, 100);
        partial_and_stops(true, 4, false, 100);
        partial_and_stops(false, 0);
        partial_and_stops(false, 2, true);
        older_goal_and_mapping(false);
        older_goal_and_mapping(true);
        older_goal_and_mapping(false, 0);
        older_goal_and_mapping(false, UINT64_MAX, 0);
        older_goal_and_mapping(false, UINT64_MAX, UINT64_MAX, 0);
        older_goal_and_mapping(false, UINT64_MAX, UINT64_MAX, UINT64_MAX, true);
        cancellation_during_publication();
        zero_and_real_domain();
        natural_control(64, 16);
        natural_control(64, 53);
        natural_control(128, 53);
        stopped_whole_query();
        if (probe)
            natural_control(1024, 53);
        std::cout << "certificate publication tests passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "FAILED: " << e.what() << '\n';
        return 1;
    }
}
