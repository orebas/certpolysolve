#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include <iostream>

namespace d = certpolysolve::detail;
using namespace reference;
static void verify(const cps_result &result, const std::vector<Complex> &known, unsigned bits = 0) {
    require(d::disjoint(result.roots), "finisher published overlapping balls");
    std::vector<reference::Rectangle> exported;
    uint64_t total = 0;
    for (const auto &root : result.roots) {
        const auto endpoint = [](const d::Endpoint &e) {
            return reference::endpoint(certpolysolve::Dyadic{e.mantissa_text(), e.exponent_text()});
        };
        const reference::Rectangle rectangle{endpoint(root.endpoints[0]), endpoint(root.endpoints[1]),
                                             endpoint(root.endpoints[2]), endpoint(root.endpoints[3]), root.count};
        exported.push_back(rectangle);
        uint64_t count = 0;
        const Complex *first = nullptr;
        bool one_location = true;
        for (const auto &z : known)
            if (rectangle.real_lower <= z.real && z.real <= rectangle.real_upper &&
                rectangle.imag_lower <= z.imag && z.imag <= rectangle.imag_upper) {
                ++count;
                if (!first) first = &z;
                else one_location = one_location && first->real == z.real && first->imag == z.imag;
                if (root.realness == CPS_REAL) require(z.imag == 0, "finisher labelled a nonreal root real");
                if (root.realness == CPS_NONREAL) require(z.imag != 0, "finisher labelled a real root nonreal");
                if (bits) {
                    const Rational re = (rectangle.real_lower + rectangle.real_upper) / 2 - z.real;
                    const Rational im = (rectangle.imag_lower + rectangle.imag_upper) / 2 - z.imag;
                    const Rational factor = Rational(Integer(1) << (2 * bits));
                    require((re * re + im * im) * factor <= z.real * z.real + z.imag * z.imag,
                            "exported midpoint missed exact relative accuracy");
                }
            }
        require(count == root.count, "original-source finisher lost root identity");
        if (root.multiplicity)
            require(root.multiplicity == count && one_location, "incorrect isolated-root multiplicity");
        total += count;
    }
    // This check uses Boost rational endpoint comparisons, independently of
    // the production ball/index predicates and the finisher's admission helper.
    reference::check_disjoint(exported);
    if (result.complete) require(total == known.size(), "finisher declared incomplete coverage complete");
}
int main(int argc,char **argv) {
    certpolysolve::ThreadScope lifetime;
    try {
        std::vector<Complex> known;
        for (int i = 1; i <= 64; ++i) known.emplace_back(i);
        reference::Polynomial coefficients{1};
        for (const auto &z : known) coefficients = reference::multiply(coefficients, {-z.real, 1});
        const auto input = reference::input(coefficients);
        d::PiecewiseRootConfig config;
        config.reuse_guards = config.reuse_polish = config.blocked_polish = true;
        config.conjugate_symmetry = config.recover_discovery = config.durable_ownership = true;
        config.local_band_error = config.aligned_polish = config.source_finisher = true;
        for (int i = 1; i < argc; ++i) {
            const std::string argument = argv[i];
            if (argument == "owned-only") config.owned_only_after_discovery = true;
            else throw std::invalid_argument("unknown finisher test variant");
        }
        d::PiecewiseRootState state(certpolysolve::detail::dense(*input.get()), config);
        cps_options options;
        options.goal = CPS_ROOT_APPROXIMATION;
        options.max_work_bits = 2048;
        options.work_units = 1;
        cps_result partial;
        // Stop immediately after admission of a resumable finisher, before
        // allowing its Newton/certificate step to consume the next work unit.
        do {
            partial = state.advance(options);
        } while (!partial.goal_met && !state.statistics().finisher_attempts &&
                 partial.progress.work_units_this_call);
        verify(partial, known);
        const auto before = state.certified_regions();
        options.cancel = [](void *) { return 1; };
        const auto cancelled = state.advance(options);
        require(cancelled.roots.size() == before, "cancellation discarded finisher proofs");
        options.cancel = nullptr;
        // Resume only through first source work, then cancel with prepared
        // caches retained. Cancelled calls must neither rebuild nor evaluate.
        do {
            partial = state.advance(options);
        } while (!partial.goal_met && !state.statistics().finisher_evaluations &&
                 partial.progress.work_units_this_call);
        const auto prepared = state.statistics().finisher_preparation_ns;
        const auto evaluations = state.statistics().finisher_evaluations;
        require(prepared && evaluations, "control missed prepared source state");
        const auto certified = state.certified_regions();
        options.cancel = [](void *) { return 1; };
        const auto prepared_cancelled = state.advance(options);
        verify(prepared_cancelled, known);
        require(prepared_cancelled.roots.size() == certified &&
                state.statistics().finisher_preparation_ns == prepared &&
                state.statistics().finisher_evaluations == evaluations,
                "cancelled prepared finisher changed proofs or performed work");
        options.cancel = nullptr;
        options.work_units = 100000;
        const auto result = state.advance(options);
        verify(result, known, 53);
        require(result.goal_met, "original-source finisher control did not finish");
        require(state.statistics().finisher_attempts > 0, "test missed the finisher admission path");
        require(state.statistics().finisher_certificates > 0, "test missed original-source publication");
        require(state.statistics().finisher_block_evaluations == state.statistics().finisher_evaluations,
                "test bypassed block/disk source evaluation");
        // A tighter query must not inherit success or a stale cost calibration
        // from the previous goal. Verify the result against exact known roots.
        auto tighter = options;
        tighter.bits = 69;
        const auto refined = state.advance(tighter);
        verify(refined, known, 69);
        require(refined.goal_met, "tighter finisher query did not complete");
        {
            // The outer state owns an exact double zero while its finisher
            // certifies the other roots against the full original polynomial.
            auto with_zero = known;
            with_zero.emplace_back(0);
            with_zero.emplace_back(0);
            const auto zero_input = reference::input(from_roots(with_zero));
            d::PiecewiseRootStatistics zero_statistics;
            const auto zero_result = d::solve_piecewise_roots(d::dense(*zero_input.get()), options,
                                                             zero_statistics, config);
            verify(zero_result, with_zero, 53);
            require(zero_result.goal_met && zero_statistics.finisher_certificates > 0,
                    "repeated-zero control missed a completed source-finisher solve");
            bool exact_zero = false;
            for (const auto &root : zero_result.roots)
                if (root.count == 2 && root.multiplicity == 2 && root.realness == CPS_REAL) {
                    exact_zero = true;
                    for (const auto &end : root.endpoints)
                        require(reference::endpoint(certpolysolve::Dyadic{end.mantissa_text(), end.exponent_text()}) == 0,
                                "the retained exact zero acquired a nonzero endpoint");
                }
            require(exact_zero, "finishing lost the exact zero's count, multiplicity or realness");
        }
        {
            // Independent exact complex roots exercise the original-source
            // certificate after rotation and scaling, not just real intervals.
            std::vector<Complex> rotated;
            const Complex scale(Rational(3) / 4, Rational(1) / 2);
            for (const auto &z : known) rotated.push_back(z * scale + Complex(1, -2));
            auto complex_coefficients = from_roots(rotated);
            // The roots stay exact, but a nonreal nonunit leading coefficient
            // exercises original versus monic source preparation as well.
            const Complex coefficient_scale(Rational(3)/8,Rational(5)/16);
            for (auto &coefficient : complex_coefficients) coefficient = coefficient * coefficient_scale;
            const auto complex_input = reference::input(complex_coefficients);
            d::PiecewiseRootStatistics complex_statistics;
            const auto complex_result = d::solve_piecewise_roots(certpolysolve::detail::dense(*complex_input.get()), options,
                                                                 complex_statistics, config);
            verify(complex_result, rotated, 53);
            require(complex_result.goal_met, "rotated complex finisher did not complete");
            require(complex_statistics.finisher_certificates > 0,
                    "complex root test missed source-finisher publication");
            require(complex_statistics.finisher_block_evaluations == complex_statistics.finisher_evaluations,
                    "complex source finisher bypassed block/disk evaluation");
            for (const auto &root : complex_result.roots)
                require(d::meets_goal(root, options, static_cast<slong>(complex_result.work_bits)),
                        "rotated complex finisher lost requested accuracy");
        }
        {
            // Real coefficients with conjugate pairs: under conjugate symmetry
            // the lower half-plane's models are skipped, so every publication
            // path, the original-source finisher included, must publish the
            // mirror in the same step. Check closure after every work unit.
            std::vector<Complex> pairs;
            for (int k = 1; k <= 32; ++k) {
                pairs.emplace_back(Rational(k), Rational(k, 2));
                pairs.emplace_back(Rational(k), Rational(-k, 2));
            }
            const auto paired = reference::input(from_roots(pairs));
            d::PiecewiseRootState mirrored(certpolysolve::detail::dense(*paired.get()), config);
            auto step = options;
            step.work_units = 1;
            const auto closed = [](const cps_result &cover) {
                auto endpoint = [](const d::Endpoint &e) {
                    return reference::endpoint(certpolysolve::Dyadic{e.mantissa_text(), e.exponent_text()});
                };
                for (const auto &root : cover.roots) {
                    const auto lo = endpoint(root.endpoints[2]), hi = endpoint(root.endpoints[3]);
                    if (lo <= Rational(0) && Rational(0) <= hi) continue;
                    bool found = false;
                    for (const auto &other : cover.roots)
                        found = found || (endpoint(other.endpoints[0]) <= endpoint(root.endpoints[1]) &&
                                          endpoint(root.endpoints[0]) <= endpoint(other.endpoints[1]) &&
                                          endpoint(other.endpoints[2]) <= -lo && -hi <= endpoint(other.endpoints[3]));
                    if (!found) return false;
                }
                return true;
            };
            cps_result current;
            for (int calls = 0; calls < 100000 && !current.goal_met; ++calls) {
                current = mirrored.advance(step);
                require(closed(current), "a published nonreal root lacks its conjugate");
                if (!current.progress.work_units_this_call) break;
            }
            verify(current, pairs, 53);
            require(current.goal_met, "conjugate-pair finisher control did not finish");
        }
        {
            // The compensated tier first (PiecewiseRootConfig::finisher_binary64): four inputs of the same kinds,
            // each answer checked against its exact roots as above. On the well-conditioned inputs the tier proves
            // owned roots itself; its certificates are among the finisher's, never beside them. On the integers 1
            // to 24 (Wilkinson's polynomial, whose roots binary64 conditions badly) what it declines is left to the
            // ball certificate or to the charts, and the solve still finishes. At a goal of 120 bits, beyond its
            // two words, it is not asked at all.
            auto binary64 = config;
            binary64.finisher_binary64 = true;
            const auto solve = [&](const certpolysolve::Polynomial &source, const std::vector<Complex> &roots,
                                   const cps_options &query, const char *what) {
                d::PiecewiseRootStatistics statistics;
                const auto answer = d::solve_piecewise_roots(d::dense(*source.get()), query, statistics, binary64);
                verify(answer, roots, static_cast<unsigned>(query.bits));
                require(answer.goal_met, what);
                require(statistics.finisher_binary64_proved <= statistics.finisher_binary64_asked &&
                            statistics.finisher_binary64_certificates <= statistics.finisher_binary64_proved &&
                            statistics.finisher_binary64_certificates <= statistics.finisher_certificates,
                        "the compensated tier's certificates are not counted among the finisher's");
                // The ledger holds the tier's passes and nothing else under their kind: none without a pass
                // (every try makes one or uses one the look-ahead made).
                require((statistics.work.finisher_machine > 0) ==
                            (statistics.finisher_binary64_ahead + statistics.finisher_binary64_tries > 0),
                        "the ledger charges the compensated tier without a pass, or a pass without a charge");
                // Until the tier has been asked nothing of its rule shows: no remembered answer, and no owner left
                // or stalled in a second pass.
                require(statistics.finisher_binary64_asked > 0 ||
                            (statistics.finisher_binary64_known == 0 && statistics.finisher_ball_passed_over == 0 &&
                             statistics.finisher_ball_stalled == 0),
                        "the compensated tier's rule acted on an input the tier was never asked about");
                return statistics;
            };
            // Smaller than the controls above (24 roots each against 64), to keep these solves to a second each:
            // the integers 1 to 24, the same turned and moved off the axis, twelve conjugate pairs, and the pairs
            // with a double zero.
            std::vector<Complex> few, rotated, pairs;
            for (int i = 1; i <= 24; ++i) few.emplace_back(i);
            const Complex scale(Rational(3) / 4, Rational(1) / 2);
            for (const auto &z : few) rotated.push_back(z * scale + Complex(1, -2));
            for (int k = 1; k <= 12; ++k) {
                pairs.emplace_back(Rational(k), Rational(k, 2));
                pairs.emplace_back(Rational(k), Rational(-k, 2));
            }
            auto with_zero = pairs;
            with_zero.emplace_back(0);
            with_zero.emplace_back(0);
            const auto wilkinson = solve(reference::input(from_roots(few)), few, options,
                                         "the compensated tier lost the integers 1 to 24");
            require(wilkinson.finisher_certificates > 0, "the Wilkinson control missed the finisher");
            const auto turned = solve(reference::input(from_roots(rotated)), rotated, options,
                                      "the compensated tier lost the rotated complex roots");
            const auto paired = solve(reference::input(from_roots(pairs)), pairs, options,
                                      "the compensated tier lost the conjugate pairs");
            const auto zeroed = solve(reference::input(from_roots(with_zero)), with_zero, options,
                                      "the compensated tier lost the input with a double zero");
            require(turned.finisher_binary64_certificates + paired.finisher_binary64_certificates +
                            zeroed.finisher_binary64_certificates > 0,
                    "the compensated tier certified no owned root on the well-conditioned controls");
            auto far = options;
            far.bits = 120;
            const auto beyond = solve(reference::input(from_roots(pairs)), pairs, far,
                                      "a goal beyond the compensated tier was not finished by the ball certificate");
            require(beyond.finisher_binary64_asked == 0 && beyond.finisher_binary64_tries == 0 &&
                        beyond.finisher_binary64_ahead == 0 && beyond.work.finisher_machine == 0,
                    "the compensated tier was asked or charged for a goal beyond its two words");
            // An input the tier is never asked about is solved as without the tier in every respect: the same
            // counted work kind by kind, the same cohorts, pilots and refusals, the same regions. For the goal
            // beyond the tier nothing at all differs; where the tier cannot hold the coefficients (below) its
            // preparation, which finds that out, is the one charge more.
            const auto same_without = [&](const certpolysolve::Polynomial &source, const cps_options &query,
                                          const d::PiecewiseRootStatistics &with, bool prepared, const char *what) {
                d::PiecewiseRootStatistics without;
                const auto plain = d::solve_piecewise_roots(d::dense(*source.get()), query, without, config);
                d::PiecewiseRootStatistics tiered;
                const auto again = d::solve_piecewise_roots(d::dense(*source.get()), query, tiered, binary64);
                auto a = with.work, b = without.work, fa = with.finishing_work, fb = without.finishing_work;
                require(prepared ? a.finisher_preparation > b.finisher_preparation :
                                   a.finisher_preparation == b.finisher_preparation, what);
                a.finisher_preparation = b.finisher_preparation = fa.finisher_preparation = fb.finisher_preparation = 0;
                require(a == b && fa == fb && with.rounds == without.rounds && with.model_bits == without.model_bits &&
                            with.certificates == without.certificates &&
                            with.finisher_attempts == without.finisher_attempts &&
                            with.finisher_refusals == without.finisher_refusals &&
                            with.finisher_certificates == without.finisher_certificates &&
                            with.finisher_evaluations == without.finisher_evaluations &&
                            with.proposals == without.proposals && with.guards == without.guards, what);
                require(plain.roots.size() == again.roots.size(), what);
                for (size_t i = 0; i < plain.roots.size(); ++i)
                    require(acb_equal(plain.roots[i].box.value(), again.roots[i].box.value()) &&
                                plain.roots[i].count == again.roots[i].count, what);
            };
            same_without(reference::input(from_roots(pairs)), far, beyond, false,
                         "a goal beyond the compensated tier is not solved as without the tier");
            // The pairs times 2^100: the constant coefficient is then 2^2400 times a number of ordinary size beside
            // a leading 1, which the tier cannot hold at one scale. The finisher runs as on the pairs, by the ball
            // certificate alone; the tier is prepared, found unavailable, and neither asked nor charged a pass.
            std::vector<Complex> large;
            for (const auto &z : pairs) large.push_back(z * Complex(Rational(Integer(1) << 100)));
            const auto unavailable = solve(reference::input(from_roots(large)), large, options,
                                           "the ball certificate did not finish where the tier is unavailable");
            require(unavailable.finisher_certificates > 0 && unavailable.finisher_binary64_asked == 0 &&
                        unavailable.finisher_binary64_ahead == 0 && unavailable.work.finisher_machine == 0,
                    "a compensated tier that cannot hold the coefficients was asked or charged");
            same_without(reference::input(from_roots(large)), options, unavailable, true,
                         "an input the compensated tier cannot hold is not solved as without the tier");
            // What follows runs once, in the test's first variant: the owned-only variant would repeat the
            // maintained recipe's solves unchanged and the others to no new purpose.
            if (argc == 1) {
            // The tier on windows of terms (finisher_windows) and the cohort at a round's end (finisher_round_end),
            // each answer checked against its exact roots. On the pairs times 2^100, where the tier on the whole
            // polynomial is unavailable, windows give the tier's certificates back. The round's last cohort
            // forms on the controls and changes no answer's correctness; with both the solves need no more
            // rounds than without.
            const auto solve_with = [&](const d::PiecewiseRootConfig &recipe, const certpolysolve::Polynomial &source,
                                        const std::vector<Complex> &roots, const char *what) {
                d::PiecewiseRootStatistics statistics;
                const auto answer = d::solve_piecewise_roots(d::dense(*source.get()), options, statistics, recipe);
                verify(answer, roots, static_cast<unsigned>(options.bits));
                require(answer.goal_met, what);
                return statistics;
            };
            auto windowed = binary64;
            windowed.finisher_windows = true;
            const auto in_windows = solve_with(windowed, reference::input(from_roots(large)), large,
                                               "the windows lost the pairs times 2^100");
            require(in_windows.finisher_window_cells > 0 && in_windows.finisher_binary64_certificates > 0 &&
                        in_windows.finisher_binary64_certificates <= in_windows.finisher_certificates,
                    "the tier on windows certified no owned root where the whole polynomial's is unavailable");
            auto ended = windowed;
            ended.finisher_round_end = true;
            uint64_t cohorts = 0;
            for (const auto &[roots, what] :
                 {std::pair<const std::vector<Complex> &, const char *>{few, "the round's last cohort lost the integers 1 to 24"},
                  {rotated, "the round's last cohort lost the rotated complex roots"},
                  {pairs, "the round's last cohort lost the conjugate pairs"},
                  {with_zero, "the round's last cohort lost the input with a double zero"},
                  {large, "the round's last cohort lost the pairs times 2^100"}}) {
                const auto source = reference::input(from_roots(roots));
                const auto before = solve_with(windowed, source, roots, what);
                const auto after = solve_with(ended, source, roots, what);
                require(before.finisher_round_end_cohorts == 0, "a cohort at a round's end was formed unasked");
                require(after.rounds <= before.rounds, "the round's last cohort cost a round");
                cohorts += after.finisher_round_end_cohorts;
            }
            // The tier's two passes under the maintained recipe, on inputs the tier declines roots of.
            // - The integers 1 to 20: the tier proves some roots and leaves the rest to the ball path's pass or to
            //   the charts. The answer is checked against the exact roots. With the tier off nothing is asked,
            //   left or stalled.
            // - The sixth iterate of z^2 + i (degree 64, the roots a Julia set's preimages of 0): the tier declines
            //   most owners, and a later cohort does not ask again where a candidate has not moved. Both answers,
            //   with the tier and without, are complete covers that agree region by region.
            {
                // Every switch of the finisher is set here, so that the test does not move with the recipe.
                auto recipe = d::maintained_piecewise_config();
                recipe.regime_exit = false;
                recipe.deflation_early_share = recipe.finisher_preparation_measured = true;
                recipe.finisher_binary64 = true;
                recipe.finisher_windows = recipe.finisher_round_end = false;
                // The cluster recipe of 23 November 2026 too: with its models at the search's places and the smaller
                // rectangle, the Julia iterate's roots are proved before the tier is asked about them again, and no
                // remembered answer is used. The maintained recipe's own answer is checked against it below.
                recipe.cluster_places = recipe.finisher_smaller_rectangle = recipe.search_polygon_starts = false;
                std::vector<Complex> twenty;
                for (int i = 1; i <= 20; ++i) twenty.emplace_back(i);
                const auto wilkinson20 = reference::input(from_roots(twenty));
                d::PiecewiseRootStatistics with, without;
                const auto proved = d::solve_piecewise_roots(d::dense(*wilkinson20.get()), options, with, recipe);
                verify(proved, twenty, static_cast<unsigned>(options.bits));
                require(proved.goal_met && with.finisher_binary64_certificates > 0 &&
                            with.finisher_binary64_certificates < with.finisher_binary64_asked,
                        "the tier did not both prove and decline roots of the integers 1 to 20");
                recipe.finisher_binary64 = false;
                const auto plain = d::solve_piecewise_roots(d::dense(*wilkinson20.get()), options, without, recipe);
                verify(plain, twenty, static_cast<unsigned>(options.bits));
                require(plain.goal_met && without.finisher_ball_passed_over == 0 && without.finisher_ball_stalled == 0 &&
                            without.finisher_binary64_asked == 0 && without.finisher_binary64_known == 0,
                        "the compensated tier's rule acted with the tier off");
                // A cancellation inside an owner's turn of the tier's pass: the resumed step is that turn again,
                // so an owner the tier then declines is left for the ball path's pass as in a solve never
                // stopped. Cancelled here at the first poll after each of the tier's asks, and resumed: the
                // passes of the ball path must be given the owners the uninterrupted solve gives them.
                {
                    struct Probe {
                        const d::PiecewiseRootState *state = nullptr;
                        uint64_t polls = 0, stop_at = 0, asked = 0;
                        std::vector<uint64_t> after_ask;
                    };
                    const auto poll = [](void *data) -> int {
                        auto &probe = *static_cast<Probe *>(data);
                        ++probe.polls;
                        const auto asked = probe.state->statistics().finisher_binary64_asked;
                        if (asked != probe.asked) {
                            probe.asked = asked;
                            probe.after_ask.push_back(probe.polls);
                        }
                        return probe.stop_at && probe.polls >= probe.stop_at;
                    };
                    using Passes = std::vector<uint64_t>;
                    const auto passes_of = [&](uint64_t stop_at, Probe &probe) {
                        Passes passes;
                        auto tier = recipe;
                        tier.finisher_binary64 = true;
                        tier.observe_finisher = [&](const d::PiecewiseFinisherEvent &event, const char *phase) {
                            const std::string name = phase;
                            if (name == "ball-pass" || name == "ball-refused") passes.push_back(event.owners);
                        };
                        d::PiecewiseRootState state(d::dense(*wilkinson20.get()), tier);
                        probe = Probe{};
                        probe.state = &state;
                        probe.stop_at = stop_at;
                        auto query = options;
                        query.cancel = poll;
                        query.cancel_data = &probe;
                        cps_result result = state.advance(query);
                        probe.stop_at = 0;
                        for (unsigned calls = 0; !result.goal_met && calls < 1000; ++calls) result = state.advance(query);
                        verify(result, twenty, static_cast<unsigned>(options.bits));
                        require(result.goal_met, "a solve cancelled in the tier's pass did not finish when resumed");
                        return passes;
                    };
                    Probe whole, probe;
                    const Passes expected = passes_of(0, whole);
                    require(whole.after_ask.size() >= 4 && !expected.empty(),
                            "the control has too few asks of the tier's or no pass of the ball path");
                    size_t differing = 0;
                    for (const uint64_t at : whole.after_ask) {
                        const Passes passes = passes_of(at, probe);
                        differing += passes != expected;
                    }
                    // Before the turn was kept, four of the ten cancellations here gave the ball path other owners.
                    require(differing == 0, "a cancellation in the tier's pass changed which owners the ball path is given");
                }
                reference::ComplexPolynomial julia{Complex(0), Complex(1)};
                for (int k = 0; k < 6; ++k) {
                    julia = reference::multiply(julia, julia);
                    julia[0] = julia[0] + Complex(0, 1);
                }
                require(julia.size() == 65, "the Julia iterate has another degree");
                const auto source = reference::input(julia);
                d::PiecewiseRootStatistics tier_on, tier_off;
                recipe.finisher_binary64 = true;
                const auto first = d::solve_piecewise_roots(d::dense(*source.get()), options, tier_on, recipe);
                recipe.finisher_binary64 = false;
                const auto second = d::solve_piecewise_roots(d::dense(*source.get()), options, tier_off, recipe);
                require(first.goal_met && second.goal_met && d::disjoint(first.roots) && d::disjoint(second.roots),
                        "the Julia iterate was not solved");
                for (const auto &a : first.roots) {
                    uint64_t met = 0, count = 0;
                    for (const auto &b : second.roots)
                        if (acb_overlaps(a.box.value(), b.box.value())) ++met, count = b.count;
                    require(met == 1 && count == a.count, "the Julia iterate's answers with and without the tier disagree");
                }
                require(tier_on.finisher_binary64_certificates > 0 && tier_on.finisher_binary64_known > 0 &&
                            tier_off.finisher_binary64_known == 0,
                        "no remembered answer of the tier's was used on the Julia iterate");
                auto maintained = d::maintained_piecewise_config();
                maintained.regime_exit = false;
                d::PiecewiseRootStatistics as_maintained;
                const auto third = d::solve_piecewise_roots(d::dense(*source.get()), options, as_maintained, maintained);
                require(third.goal_met && d::disjoint(third.roots), "the maintained recipe did not solve the Julia iterate");
                for (const auto &a : first.roots) {
                    uint64_t met = 0, count = 0;
                    for (const auto &b : third.roots)
                        if (acb_overlaps(a.box.value(), b.box.value())) ++met, count = b.count;
                    require(met == 1 && count == a.count,
                            "the Julia iterate's answers with and without the cluster recipe disagree");
                }
            }
            // What the cohort at a round's end is for, and the windows on a dense input: the maintained recipe on
            // coefficients sqrt(binomial(n, k)) (u + i v), the square root to 64 bits and u, v integers of [-8, 8] from
            // a fixed generator (a random-looking, well-conditioned input; the plain sqrt(binomial) polynomial is
            // not one). Its charts at 16 model bits isolate the roots and certify few to the goal, since what such a
            // model leaves out is 2^-32 of the largest term.
            // - n = 384: the tier holds the coefficients (they span 2^190). Without the round's last cohort a
            //   second round is built at 64 model bits; with it the solve ends in its first.
            // - n = 2304: the coefficients span 2^1150 on each side, beyond the tier at one scale. With windows
            //   and the cohort the solve ends in its first round and the tier proves most roots; without windows
            //   the same cohort finishes them by ball steps.
            // The roots are not known exactly, so the two answers of a degree are checked against each other: both
            // complete covers of regions that meet the goal, each region of one meeting exactly one of the other,
            // with its count.
            {
                const auto elliptic = [](int degree) {
                    reference::ComplexPolynomial p;
                    reference::Integer binomial = 1;
                    uint64_t state = 20261120;
                    const auto next = [&state] {
                        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
                        return static_cast<int>((state >> 33) % 17) - 8;
                    };
                    for (int k = 0; k <= degree; ++k) {
                        if (k) binomial = binomial * (degree - k + 1) / k;
                        const Rational size = Rational(boost::multiprecision::sqrt(binomial << 128)) /
                                              Rational(reference::Integer(1) << 64);
                        int u = next(), v = next();
                        if (!u && !v) u = 1;
                        p.push_back(Complex(size * u, size * v));
                    }
                    return reference::input(p);
                };
                const auto run = [&](const certpolysolve::Polynomial &source, int degree,
                                     const d::PiecewiseRootConfig &recipe, d::PiecewiseRootStatistics &statistics) {
                    const auto answer = d::solve_piecewise_roots(d::dense(*source.get()), options, statistics, recipe);
                    require(answer.goal_met && answer.complete && d::disjoint(answer.roots),
                            "a solve of sqrt(binomial) coefficients did not finish with a disjoint cover");
                    uint64_t counted = 0;
                    for (const auto &root : answer.roots) {
                        counted += root.count;
                        require(d::meets_goal(root, options, 256), "a region of the sqrt(binomial) solve misses the goal");
                    }
                    require(counted == static_cast<uint64_t>(degree), "the sqrt(binomial) cover's counts are not the degree");
                    return answer;
                };
                const auto agree = [](const cps_result &first, const cps_result &second) {
                    for (const auto &a : first.roots) {
                        uint64_t met = 0, count = 0;
                        for (const auto &b : second.roots)
                            if (acb_overlaps(a.box.value(), b.box.value())) ++met, count = b.count;
                        require(met == 1 && count == a.count, "two answers of one sqrt(binomial) input disagree");
                    }
                };
                auto recipe = d::maintained_piecewise_config();
                recipe.regime_exit = false;
                recipe.deflation_early_share = recipe.finisher_preparation_measured = true;
                recipe.finisher_binary64 = recipe.finisher_windows = true;
                {
                    const auto source = elliptic(384);
                    d::PiecewiseRootStatistics without, with;
                    recipe.finisher_round_end = false;
                    const auto first = run(source, 384, recipe, without);
                    recipe.finisher_round_end = true;
                    const auto second = run(source, 384, recipe, with);
                    agree(first, second);
                    require(without.finisher_round_end_cohorts == 0 && without.rounds == 2 &&
                                with.finisher_round_end_cohorts > 0 && with.rounds == 1 &&
                                with.finisher_binary64_certificates > 0 && with.finisher_window_cells == 0,
                            "the round's last cohort did not end the degree-384 solve in its first round");
                    cohorts += with.finisher_round_end_cohorts;
                }
                {
                    const auto source = elliptic(2304);
                    d::PiecewiseRootStatistics windows_on, windows_off;
                    recipe.finisher_round_end = true;
                    const auto first = run(source, 2304, recipe, windows_on);
                    recipe.finisher_windows = false;
                    const auto second = run(source, 2304, recipe, windows_off);
                    agree(first, second);
                    require(windows_on.rounds == 1 && windows_on.finisher_window_cells > 0 &&
                                10 * windows_on.finisher_binary64_certificates > 9 * 2304 &&
                                windows_on.finisher_window_withheld == 0,
                            "the windows did not finish the degree-2304 solve in its first round");
                    require(windows_off.finisher_binary64_asked == 0 && windows_off.finisher_window_cells == 0 &&
                                windows_off.finisher_certificates > 0,
                            "without windows the tier was asked for coefficients it cannot hold");
                    cohorts += windows_on.finisher_round_end_cohorts;
                }
            }
            std::cout << "windows: " << in_windows.finisher_binary64_certificates << " of "
                      << in_windows.finisher_certificates << " in " << in_windows.finisher_window_cells
                      << " cells; cohorts at a round's end on the dense controls: " << cohorts << '\n';
            } // the first variant only
            std::cout << "compensated tier: wilkinson " << wilkinson.finisher_binary64_certificates << " of "
                      << wilkinson.finisher_certificates << ", rotated " << turned.finisher_binary64_certificates
                      << " of " << turned.finisher_certificates << ", pairs " << paired.finisher_binary64_certificates
                      << " of " << paired.finisher_certificates << ", with zero "
                      << zeroed.finisher_binary64_certificates << " of " << zeroed.finisher_certificates << '\n';
        }
        std::cout << "finisher attempts=" << state.statistics().finisher_attempts
                  << " certificates=" << state.statistics().finisher_certificates
                  << " evaluations=" << state.statistics().finisher_evaluations << '\n';
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
