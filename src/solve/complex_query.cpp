#include "solve/complex_query.hpp"
#include "solve/query_execution.hpp"
#include "solve/solve_state.hpp"
#include "solve/prepared_piecewise.hpp"
#include "solve/piecewise_residual_finisher.hpp"
#include "solve/policies.hpp"
#include "solve/real_line_routing.hpp"
#include "methods/direct/small_degree.hpp"
#include "numeric/exact/exact_preprocessing.hpp"
#include "core/telemetry.hpp"

namespace certpolysolve::detail {
namespace {
// The route of each factor of a prepared input that is not square-free: each factor is solved as Auto would solve it
// were it the input, and the regions it gives count with the factor's multiplicity (prepared_piecewise.cpp). A factor
// of degree 3 or more is asked what the dispatch below asks an input: the selector, without the modular proof (a
// factor of the decomposition is square-free), so piecewise where the factor's own estimate is below the global sweep
// budget; and then, where the dispatch asks the all-real pass (`real_line_guard`: exact real coefficients and the
// accuracy or the approximation goal), the secular route after all for a factor that the pass seeds at every root,
// with the pass kept for that solve. A factor of degree 1 or 2 takes the closed forms and is not asked. A factor in x^k
// is not asked either (the estimate would read the polynomial in y = x^k): it takes the secular route.
std::optional<std::vector<SplitFactorChoice>> factor_choices(const SquarefreePreparation &preparation,
                                                             const cps_options &options, bool real_line_guard) {
    if (preparation.cancelled || preparation.factors.empty()) return std::nullopt;
    std::vector<SplitFactorChoice> choices(preparation.factors.size());
    for (size_t i = 0; i < preparation.factors.size(); ++i) {
        const auto &factor = preparation.factors[i];
        if (factor.polynomial.coefficients.size() <= 3) continue;
        auto &choice = choices[i];
        if (factor.power != 1) {
            // A factor in x^k takes the secular method as a solve of its own, which solves it in y = x^k, and its
            // roots are lifted (prepared_piecewise.cpp); it is not asked, as the selector's estimate would read the
            // polynomial in y. The other factors keep their routes. Until 2 December 2026 such a factor sent the
            // whole input to the secular method.
            choice.selection.route = AutoRoute::Secular;
            choice.selection.reason = "factor-in-a-power-of-x";
            continue;
        }
        choice.selection = select_auto_route(factor.polynomial, options, false);
        if (choice.selection.route == AutoRoute::Piecewise && real_line_guard &&
            real_query::exact_input(factor.polynomial)) {
            auto hint = real_line_check(factor.polynomial.coefficients, options);
            if (hint && seeds_every_root(*hint)) {
                choice.selection.route = AutoRoute::Secular;
                choice.selection.reason = "every-root-seeded-before-piecewise";
                choice.real_line_seeds = std::move(hint);
            }
        }
    }
    return choices;
}
} // namespace
ComplexQueryState::ComplexQueryState(QueryInput &source, bool preserve_piecewise_proofs)
    : source_(source), preserve_piecewise_proofs_(preserve_piecewise_proofs) {}
ComplexQueryState::~ComplexQueryState() = default;
cps_result ComplexQueryState::advance(cps_options &next, uint64_t degree) {
    if (advanced_) throw std::logic_error("a complex query state is advanced once");
    advanced_ = true;
    auto &input = source_.input;
    auto &terms = source_.terms;
    auto &program = source_.program;
    auto &secular = source_.secular;
    const auto polynomial = [&] { return source_.polynomial(); };
    const auto dense_input = [&]() -> DensePolynomial & { return source_.dense_input(); };
    if (next.goal == CPS_ROOT_ISOLATION && !next.real_only) {
        // Validated exact coefficient input. This goal requests no width and
        // gets exclusive subdivision service, independently of the numerical selector.
        cps_options isolation = next;
        isolation.bits = 0; // no accuracy target; the driver starts at its 64-bit minimum
        isolation.absolute_tolerance = Number();
        global = std::make_unique<SolveState>(std::move(dense_input()), standalone_subdivision_policy());
        input.reset();
        auto result = global->advance(&isolation);
        result.diagnostics = "auto-route=complex-isolation (native subdivision); " + result.diagnostics;
        return result;
    }
    // Auto on an exact coefficient list makes the exact preparation here, once, before it chooses a route, and hands
    // it to the method that takes the input (PreparedInput; 1 December 2026). Every other query's method prepares
    // for itself, from the selector's reading of the input and the query alone.
    bool all_real_seeds = false;
    std::optional<RealLineSeedHint> all_real_hint;
    std::optional<PreparedInput> prepared;
    // The route of each factor of a prepared input that is not square-free, where one of them takes piecewise: the
    // factors are then solved one by one (PreparedPiecewiseState).
    std::vector<SplitFactorChoice> split_choices;
    // Degree 1 to 4: the closed forms on exact input, before the selector (small_degree.cpp). A stopped
    // attempt retains its work and any proved cover. Fallback gets only the unspent allowance.
    std::optional<cps_result> direct_attempt;
    if (next.method == CPS_METHOD_AUTO && polynomial() && degree >= 1 && degree <= 4) {
        direct_attempt = direct_small_degree(dense_input(), next);
        if (direct_attempt) {
            const uint64_t spent = direct_attempt->progress.work_units_this_call;
            if (direct_attempt->goal_met || direct_attempt->termination == CPS_CANCELLED ||
                spent >= next.work_units) {
                direct_attempt->diagnostics = "auto-route=direct (closed form); " + direct_attempt->diagnostics;
                return std::move(*direct_attempt);
            }
            next.work_units -= spent;
        }
    }
    if (next.method == CPS_METHOD_AUTO && polynomial()) {
        // From the terms where the selection needs no coefficient list (a real-only query, a power
        // composite), else from the list.
        std::optional<AutoSelection> by_terms;
        if (!input) by_terms = select_auto_route(*terms, next);
        // Exact real coefficients: a factor whose roots are all real starts from the all-real seed pass's
        // seeds instead of the circles, on the secular route and on piecewise's hand-off to it, as the
        // real-only route's nested query does (docs/real-line-seed-pass-design-20261020.md). Read before
        // the input moves into the preparation or the route below. Forced methods keep the circles.
        all_real_seeds = input ? real_query::exact_input(*input) : real_query::exact_input(*terms);
        // The preparation is exact work, and the method's first counted unit where the method makes it: a call
        // with no work to spend, or one already cancelled, makes none here and is routed as before, by the
        // selector with its own square-free proof. So is a staged or lifted query, whose wrapper owns its recipe.
        // A term list that the selector could not decide from its terms is expanded here, as before, and prepared
        // like a coefficient list (the public call's input arrives as terms).
        const bool prepare_here = !by_terms && next.work_units && !next.cancelled() && !next.staged_goal &&
                                  !next.program_lift_factor;
        if (by_terms) selection = *by_terms;
        else if (!prepare_here) selection = select_auto_route(dense_input(), next);
        else selection = select_auto_route(dense_input(), next, false); // its own tests and the estimate; no proof
        if (prepare_here && selection.estimated) {
            // The input, set apart from its zero roots and written in its power of x, is proved square-free or
            // split exactly into square-free factors, one for each multiplicity (prepare_squarefree_input), and the
            // route follows from that:
            // - proved square-free, the estimate decides, as the selector with its proof decided;
            // - split, each factor takes the route it would take as an input (factor_choices); where none takes
            //   piecewise, the secular method takes the whole input with the preparation;
            // - neither (an exact allowance refused it, or it was cancelled), the secular method, as before.
            prepared = PreparedInput::make(std::move(dense_input()), next, maintained_piecewise_config().power_composition);
            const auto &preparation = prepared->preparation();
            const bool estimate_passes = selection.route == AutoRoute::Piecewise;
            size_t asked = 0, piecewise_factors = 0;
            std::optional<std::vector<SplitFactorChoice>> choices;
            if (!preparation.nonzero_squarefree) {
                StageTimer timer(selection.elapsed_ns);
                const bool real_line_guard = next.goal == CPS_ROOT_ACCURACY || next.goal == CPS_ROOT_APPROXIMATION;
                choices = factor_choices(preparation, next, real_line_guard);
                if (choices)
                    for (size_t i = 0; i < choices->size(); ++i)
                        if (preparation.factors[i].polynomial.coefficients.size() > 3) {
                            ++asked;
                            piecewise_factors += (*choices)[i].selection.route == AutoRoute::Piecewise;
                        }
            }
            if (preparation.nonzero_squarefree && !preparation.cancelled) {
                if (!estimate_passes) selection.route = AutoRoute::Secular;
            } else if (piecewise_factors) {
                selection.route = AutoRoute::Piecewise;
                selection.reason = piecewise_factors == asked ? "piecewise-estimate-on-square-free-factors"
                                                              : "square-free-factors-by-their-own-routes";
                split_choices = std::move(*choices);
            } else {
                selection.route = AutoRoute::Secular;
                selection.reason = "global";
                // The secular route on the whole input. Its factors are these: the one the all-real pass seeded at
                // every root starts from that pass (the first such, as the route keeps one hint).
                if (choices)
                    for (auto &choice : *choices)
                        if (choice.real_line_seeds) {
                            all_real_hint = std::move(choice.real_line_seeds);
                            break;
                        }
            }
        }
        // The coefficient list from here on: in the preparation where one was made.
        const auto coefficient_list = [&]() -> const DensePolynomial & { return prepared ? prepared->input() : *input; };
        // Where the selector sends such an input to piecewise, a query for all roots takes the secular route
        // instead when the pass seeds every root of the input's primitive polynomial: on all-real inputs
        // piecewise ran to its deadline where the seeded secular route finishes (docs/allroots-seed-routing-
        // note-20261020.md). Dense input only: a term form is not expanded for it. A pass that seeds fewer
        // or stops is kept for piecewise's hand-off to secular (below), whose start would run it again on
        // the same polynomial (dev/docs/slowdowns-20261029.md). A split input's factors were each asked already.
        if (all_real_seeds && input && selection.route == AutoRoute::Piecewise && split_choices.empty() &&
            (next.goal == CPS_ROOT_ACCURACY || next.goal == CPS_ROOT_APPROXIMATION)) {
            all_real_hint = real_line_check(coefficient_list().coefficients, next);
            if (all_real_hint && seeds_every_root(*all_real_hint)) {
                selection.route = AutoRoute::Secular;
                selection.reason = "every-root-seeded-before-piecewise";
            }
        }
    }
    if (next.method == CPS_METHOD_PIECEWISE || selection.route == AutoRoute::Piecewise) {
        auto config = maintained_piecewise_config();
        // The counted-parent recentering and the original-source window run whatever the caller set: no behaviour
        // depends on whether a setting was left at its default (29 November 2026). Until then both ran only
        // under the automatic work budget, so no check with an explicit budget ever ran them. The window is
        // restricted to coefficient input.
        config.counted_parent_recenter = true;
        config.finisher_ball_overflow_window = polynomial();
        if (polynomial() && next.method == CPS_METHOD_AUTO)
            config.residual_finisher = finish_piecewise_residual;
        config.certificate_attempt = selection.attempt_first;
        config.certificate_attempt_fallback = selection.piecewise_operations;
        config.certificate_attempt_pass_limit = selection.attempt_pass_limit;
        config.certificate_attempt_prices = selection.attempt_prices;
        if (selection.route == AutoRoute::Piecewise) {
            config.regime_exit_estimate = selection.piecewise_operations;
            // Auto's piecewise leaves after a round that covers no new root (PiecewiseRootConfig::stall_exit).
            config.stall_exit = true;
        } else if (next.method == CPS_METHOD_PIECEWISE) {
            // The caller's piecewise leaves as Auto's route does where the selector would choose
            // piecewise (its estimate), and after the global route's minimum budget in binary64
            // operations where it would not (PiecewiseRootConfig::caller_method; chosen among
            // measured exit rules). The selector reads only the input and the query, not the method.
            // History: docs/code-history-20261021.md, session.cpp 8.
            config.caller_method = true;
            // The forced method bounds the last ring in both its construction and its own shadow price.
            // Changing Auto would require selecting this policy in Auto's admission and construction together.
            config.ring_policy = PiecewiseRingPolicy::BoundTerminalWork;
            auto as_auto = next;
            as_auto.method = CPS_METHOD_AUTO;
            const auto would = select_auto_route(dense_input(), as_auto, true, config.ring_policy);
            if (would.route == AutoRoute::Piecewise)
                config.regime_exit_estimate = would.piecewise_operations;
        }
        // Piecewise hands its non-final stops to secular (below).
        fallback = std::make_unique<DensePolynomial>(prepared ? prepared->input() : dense_input());
        piecewise = prepared ? std::make_unique<PreparedPiecewiseState>(std::move(*prepared), std::move(config),
                                                                        std::move(split_choices))
                             : std::make_unique<PreparedPiecewiseState>(std::move(dense_input()), std::move(config));
    } else if (program) {
        // Auto and classical take the classical recipe (refinement Aberth: the direct packet on the
        // program's evaluations), secular the secular recipe. No selector: Auto's coefficient
        // routing is untouched.
        global = std::make_unique<SolveState>(
            *program, maintained_method_policy(next.method == CPS_METHOD_SECULAR ? CPS_METHOD_SECULAR
                                                                                : CPS_METHOD_CLASSICAL));
    } else {
        const auto method = selection.route == AutoRoute::Secular ? CPS_METHOD_SECULAR : next.method;
        // Enable the complete global policy for direct exact coefficient Auto
        // queries. Staged real/program wrappers and piecewise's handoff below
        // retain their own recipes and separately stated whole-query accounts.
        const bool complete = next.method == CPS_METHOD_AUTO && polynomial() && source_.exact_coefficients() &&
                              !next.staged_goal && !next.program_lift_factor;
        const auto policy = complete ? complete_global_policy(method) : maintained_method_policy(method);
        // With the preparation where the dispatch made it: the recipe takes its products and does not make them again.
        global = prepared ? std::make_unique<SolveState>(std::move(*prepared), policy) :
                 polynomial() ? std::make_unique<SolveState>(std::move(dense_input()), policy) :
                                std::make_unique<SolveState>(*secular, policy);
        if (all_real_hint) global->hint_real_line_seeds(std::move(*all_real_hint));
    }
    input.reset();
    secular.reset();
    program.reset();
    cps_options routed = next;
    if (all_real_seeds) routed.real_line_seeds = true;
    auto result = piecewise ? piecewise->advance(next) : global->advance(&routed);
    // Piecewise hands off every stop that is not the caller's: the
    // regime exit (it spent more than a global solve's predicted cost),
    // its precision budget, or a storage or range refusal, which is
    // permanent for this state. Secular reaches the complete method within the
    // same budgets. A spent work budget or a cancellation is the
    // caller's stop and stays with piecewise.
    // History: docs/code-history-20261021.md, session.cpp 9.
    // Own the snapshot: the handoff below destroys the piecewise state before
    // using its refusal flags to describe the new route.
    const auto piecewise_stats = piecewise ? piecewise->statistics() : PiecewiseRootStatistics{};
    const bool hand_off = piecewise && fallback && !result.goal_met && !next.cancelled() &&
                          (piecewise_stats.regime_exits || piecewise_stats.storage_refusals ||
                           piecewise_stats.range_refusals ||
                           result.progress.stop_reason == CPS_STOP_PRECISION);
    if (hand_off) {
        // The maintained secular recipe solves the original input. Retained
        // proofs can improve its stopped answer after numerical work ends.
        // The call's work budget is
        // charged once: secular gets what piecewise left.
        const uint64_t spent = result.progress.work_units_this_call;
        carried.carry(result);
        if (preserve_piecewise_proofs_ && !next.real_only)
            global = std::make_unique<SolveState>(std::move(*piecewise).release_handoff(),
                                                  maintained_method_policy(CPS_METHOD_SECULAR));
        else
            global = std::make_unique<SolveState>(std::move(*fallback),
                                                  maintained_method_policy(CPS_METHOD_SECULAR));
        piecewise.reset();
        // The routing check's pass, where it ran: the factor that equals its polynomial starts from its
        // outcome instead of running it again (SolveState::Impl, the factors' preparation).
        if (all_real_hint) global->hint_real_line_seeds(std::move(*all_real_hint));
        fallback.reset();
        routed.method = CPS_METHOD_SECULAR;
        // A solve of its own under the iteration budget, with the whole of it (cps_options::max_iterations); the
        // call's work budget is shared.
        routed.work_units = routed.work_units > spent ? routed.work_units - spent : 0;
        handoff = piecewise_stats.regime_exits      ? "piecewise regime exit to secular; "
                  : piecewise_stats.storage_refusals ? "piecewise storage refusal to secular; "
                  : piecewise_stats.range_refusals   ? "piecewise range refusal to secular; "
                                                     : "piecewise precision budget to secular; ";
        result = global->advance(&routed);
        result.progress.work_units_this_call += spent;
        carried.add_to(result);
        result.diagnostics = handoff + result.diagnostics;
        result.handoff = piecewise_stats.regime_exits      ? CPS_HANDOFF_REGIME_EXIT
                         : piecewise_stats.storage_refusals ? CPS_HANDOFF_STORAGE
                         : piecewise_stats.range_refusals   ? CPS_HANDOFF_RANGE
                                                            : CPS_HANDOFF_PRECISION;
    }
    if (piecewise_stats.recenter_checks) {
        result.diagnostics += "; counted jet checks=" + std::to_string(piecewise_stats.recenter_checks) +
            " located=" + std::to_string(piecewise_stats.recenter_located) +
            " levels=" + std::to_string(piecewise_stats.recenter_levels) +
            " finished=" + std::to_string(piecewise_stats.recenter_roots);
    }
    if (piecewise_stats.stall_exits)
        result.diagnostics += "; piecewise stall exits=" + std::to_string(piecewise_stats.stall_exits) +
                              " rounds=" + std::to_string(piecewise_stats.rounds);
    if (piecewise_stats.residual_units) {
        result.diagnostics += "; residual factor missing=" + std::to_string(piecewise_stats.residual_missing) +
            " certified=" + std::to_string(piecewise_stats.residual_certified) +
            " work=" + std::to_string(piecewise_stats.residual_units) +
            " original-values=" + std::to_string(piecewise_stats.residual_original_values) +
            " held-visits=" + std::to_string(piecewise_stats.residual_owner_visits);
    }
    if (next.method != CPS_METHOD_AUTO) {
        const char *name = next.method == CPS_METHOD_CLASSICAL ? "classical" :
                           next.method == CPS_METHOD_SECULAR ? "secular" : "piecewise";
        result.diagnostics = std::string("method=") + name + "; " + result.diagnostics;
    } else if (*selection.reason) { // the selector's reason; empty where it did not run
        result.diagnostics = std::string("auto-route=") + detail::name(selection.route) + " (" +
                             selection.reason + "); " + result.diagnostics;
    }
    if (direct_attempt) {
        CarriedStatistics direct_statistics;
        direct_statistics.carry(*direct_attempt);
        direct_statistics.add_to(result);
        const uint64_t spent = direct_attempt->progress.work_units_this_call;
        result.progress.work_units_this_call = resources::add(result.progress.work_units_this_call, spent);
        result.diagnostics = "closed-form attempt spent " + std::to_string(spent) + " work units; " +
                             result.diagnostics;
    }
    // A region whose imaginary ends exclude zero holds nonreal roots only, whatever route proved it. Since 29
    // November 2026 every complex query says so; until then piecewise and the certificate attempt left such
    // regions unknown while the global driver labelled them (one linear pass over the exported ends).
    for (auto &root : result.roots)
        mark_nonreal_from_endpoints(root);
    return result;
}
cps_result solve_complex_query(const DensePolynomial &input, const cps_options &options) {
    if (options.real_only || options.region.set())
        throw std::invalid_argument("complex query requires all-complex roots without a region");
    QueryInput source(input);
    ComplexQueryState state(source);
    QueryExecution query(source, &options);
    if (query.refusal) return std::move(*query.refusal);
    return query.run([&] { return state.advance(query.next, query.degree); });
}
} // namespace certpolysolve::detail
