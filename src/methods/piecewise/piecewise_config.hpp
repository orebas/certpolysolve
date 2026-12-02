#pragma once
// The piecewise recipe, its precision ladder entry and observer contracts. These
// describe a solve without depending on its controller, models or statistics layout.
#include "core/cover.hpp"
#include "core/resource_limits.hpp"
#include "methods/piecewise/piecewise_estimate.hpp"
#include "methods/piecewise/piecewise_residual.hpp"
#include "platform/kernel_variant.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>

namespace certpolysolve::detail {
struct PiecewiseRootStatistics;
struct PiecewiseRootSnapshot;
struct PiecewisePopulationSnapshot;
struct RootModel;
struct PiecewiseTransformCapture;
struct PiecewiseTransformEvent {
    uint64_t length = 0, model_bits = 0, arithmetic_bits = 0, row = 0, execution_ns = 0;
};
struct PiecewiseCandidateEvent {
    uint64_t candidate = UINT64_MAX, model_bits = 0, arithmetic_bits = 0;
    bool carried = false, model_stopped = false, newly_certified = false, improved = false;
    int failure = 0;
    double error_log2 = 0, margin_log2 = 0, correction_log2 = 0;
    bool component_terms_available = false;
    std::array<double, 5> component_log2{}; // band, model tail, jet tail, arithmetic, constant
    uint64_t model = 0, local_degree = 0, owner = UINT64_MAX;
    uint64_t seed_ns = 0, final_ns = 0;
    // The failure as the certificate reported it, -1 when proved (the same as `failure` since W8's S2 deleted the one
    // reclassification, aligned_escalation; kept for the observers' records).
    int raw_failure = 0;
    uint64_t source = 0;
};
struct PiecewiseSelectionEvent {
    uint64_t source = 0, candidate = 0, model = 0, model_bits = 0, arithmetic_bits = 0;
    bool moved = false, indexed_in_disk = false, current_in_disk = false;
    double radius_log2 = 0, indexed_norm = 0, current_norm = 0;
};
struct PiecewisePolishEvent {
    uint64_t candidate = UINT64_MAX, model = 0, local_degree = 0;
    uint64_t model_bits = 0, arithmetic_bits = 0, evaluations = 0, nanoseconds = 0;
    // Read-only state at entry; zero means no active carried-owner proof.
    uint64_t owner_count = 0, source = 0;
    uint64_t model_stops = 0, rounding_stops = 0, step_stops = 0, reused = 0;
    uint64_t nonimproving_steps = 0, iteration_limit = 0, domain_stops = 0, derivative_stops = 0;
};
struct PiecewiseFinisherEvent {
    uint64_t source = 0, arithmetic_bits = 0, covered = 0;
    uint64_t owners = 0, position = 0;
    // Counted work (counted_work's unit): the cohort's budget, what it has
    // spent, and the parts of that.
    double budget = 0, spent = 0, pilot = 0, preparation = 0, step = 0;
    double admission = 0, marginal_pilot = 0;
    bool certificate = false;
};
struct PiecewiseRootConfig {
    // Explicit construction scratch allowance, independent of degree. The
    // caller may restrict it; unspecified means the addressable range.
    size_t model_storage_bytes = std::numeric_limits<size_t>::max();
    PiecewiseRingPolicy ring_policy = PiecewiseRingPolicy::ClipAtWindow;
    // Value initialization retains the explicit baseline for private ablations.
    // The prepared standalone entry uses the maintained configuration below.
    bool reuse_guards = false;
    bool recover_discovery = false;
    bool reuse_polish = false;
    bool conjugate_symmetry = false;
    // C1 prototype (docs/c1-axis-charts-note-20261015.md): build only the charts whose centre lies on the
    // real axis (sector 0 and S/2 of each ring); their rows' outputs as a sum and an alternating sum.
    bool axis_only = false;
    // Rounds an axis-mode solve may take before it stops short (0: no limit): Auto's attempt before the complex
    // route takes heuristics::axis_attempt_rounds, since on the corpus the axis mode answered faster than Auto
    // only in its first rounds. History: docs/code-history-20261021.md, piecewise_roots.hpp 1.
    uint64_t axis_rounds = 0;
    bool blocked_polish = false;
    bool detailed_accounting = false;
    bool error_components = false;
    bool local_band_error = false;
    bool aligned_polish = false;
    // Qualified original-coefficient block/disk refinement and certificate.
    // Historical representation/evaluator ablations live outside the core.
    bool source_finisher = false;
    // The source finisher asks the certificate attempt's compensated tier first (certify/attempts/
    // compensated_certificate.hpp): at the binary64 point nearest an owned root's candidate, the input and its
    // derivative by the compensated Horner scheme, one Newton step and Rouché's circles, every rounding bounded in
    // binary64. It proves what the finisher's ball certificate proves, exactly one root of the input in a
    // goal-sized rectangle, in a few binary64 passes over the coefficients, where the ball path evaluates the input
    // twice at the round's precision (181 bits and 22 ms an evaluation at degree 131,072, 19 November 2026). A
    // cohort then has two passes (advance_finisher): the tier's, and the ball path's on the owners the tier left
    // (it declines for a goal of 106 bits or more, bounds too wide for the root's conditioning, and coefficients
    // it cannot hold at one binary64 scale), under the rule the ball path always ran by. So the tier changes
    // which owners the ball path is left with and never when the ball path may run; an input the tier is never
    // asked about is solved as without it.
    bool finisher_binary64 = false;
    // The finisher's source charges its preparation (an enclosure of every coefficient at the round's precision and
    // the evaluator built on it) what it was measured to take, 0.12 of an operation a coefficient, in place of
    // the 3 that were kept when a coefficient copy was removed (PiecewiseFinisherSource). The charge is spent from
    // the allowance of the cohort whose first evaluation prepares the source: at 3 it is 21 ball steps at degree
    // 40 and 65 at degree 1,000, so that cohort is stopped after one certificate whatever it could afford.
    // Without the compensated tier that is the round's first cohort, which could afford little else; with the
    // tier it is the first cohort the ball path's estimate admits (20 November 2026, a degree-40 input: at 3
    // operations the solve with the tier does 2.7% more counted work than without it, at 0.12 it does 2.4% less).
    bool finisher_preparation_measured = false;
    // Where that tier is unavailable (it holds every coefficient at one binary64 scale, so not coefficients spread
    // over more than binary64's range), the same tier on a window of the input's terms about the root's modulus,
    // rescaled, with a rigorous bound on the terms left out (finishing/piecewise_finisher_windows.hpp): the same
    // statement, one root of the input in a goal-sized rectangle. Needs finisher_binary64. Off in the maintained
    // recipe.
    bool finisher_windows = false;
    // A rescaled original-coefficient window can replace a priced ball turn
    // after the whole tier's underflow allowance overflows at the same point.
    bool finisher_ball_overflow_window = false;
    // Deflated discovery (seed_missing_roots) runs at a round's end when the round owned no new root, or when
    // every owned root is at the goal, and may spend what the round spent. With this, under the second reason alone
    // (the round did own new roots) it may spend an eighth of that. The second reason was written when owned roots
    // reached the goal late, rung by rung; with the finisher's tier they reach it in the round that isolates them,
    // so the reason holds at the first rung of any input whose roots are discovered over several rungs, and a
    // search that finds nothing there costs a round again each time: 256 sweeps that seed nothing on a resultant
    // of degree 769, 30% more work (20 November 2026).
    bool deflation_early_share = false;
    // With divisor_half_charts: in a round that built half the charts on some ring, that share is a quarter. The
    // eighth was set against rounds at the full density; halving a round's charts at most halves its work, so a
    // quarter of such a round is at least the eighth of the same round at the full density. With the eighth there the
    // search is cut off and, a rung being searched once, the solve climbs rungs it did not need: four rounds for one at
    // a 20-bit goal on a Mahler input of degree 255 (24 November 2026). On the inputs where an eighth cut the search off,
    // its needs at half density reached 0.24 of the round; at a half or the round's whole work, some inputs lost more
    // (their searches seed roots the next round finds anyway). On in the maintained recipe (24 November 2026).
    bool deflation_share_follows_density = false;
    // A finisher cohort at a round's end as well. The cohorts at batch boundaries leave three kinds of owners:
    // those the round's last batch made (no boundary follows it); those a cohort could not afford, since a round's
    // last batches are small and so are the allowances they bring; and every owner of a round whose charts isolate
    // the roots and certify none to the goal, since a boundary's cohort waits for the round's first certificate.
    // Without this they wait for the next round, which is then built for them: for 17 roots of 65,536 on a random
    // polynomial of that degree, where the second round's start cost 7 s of 83, and for all 16,384 on
    // sqrt(binomial) coefficients (20 November 2026). The cohort may spend what the round's models cost to build:
    // with the boundaries' allowances, the finisher's whole spending stays within twice the construction's.
    bool finisher_round_end = false;
    // Exact p(x) = x^s product q_j(x^k_j)^m_j preparation and outward lifting;
    // on in the maintained recipe (maintained_piecewise_config).
    bool power_composition = false;
    bool durable_ownership = false;
    // A model's transform runs in fixed-point integers (fixed_transform.hpp) where a word of at most
    // FixedTransform::maximum_limbs limbs reaches the working precision; FLINT's ball transform otherwise. It stands in for the ball transform at the same precision: its error is at most one
    // unit in the last place of the largest input at that precision, by a bound known before it runs.
    bool fixed_fft = false;
    // Skip a local error calculation only when it cannot change polishing's
    // stopping predicate. Final certificates still calculate their own bound.
    bool reuse_polish_bound = false;
    // Degree and local remainder use the same proved Taylor-order provenance.
    // The analytic remainder always covers the actual omitted Taylor terms.
    bool adaptive_taylor = false;
    // A ring's models divide the band by z to the middle of its terms within (model bits + 16)/2 bits of the largest
    // at the ring's mid-radius, where the ring is thin (8 R <= gamma) and its band has more than model bits + 16
    // terms; elsewhere, and when off, by z to the band's lowest index (piecewise_models.cpp, "The divisor").
    // Needs adaptive_taylor. On in the maintained recipe. Auto's admission estimate counts a ring's rows to their
    // cap whichever divisor the ring takes.
    bool middle_divisor = false;
    // On a ring that takes another divisor, and whose omitted terms could support the goal there (their bound at the
    // ring's edges or mid-radius is below 2^-(goal bits + 16) of the band), the rows go on past the 2^-m allowance
    // until the proved tail, taken at 3/4 of a chart's radius, is below 2^-(goal bits + 16) of the band's least
    // bound, where m more rows provably reach that (m = 16 + model bits; piecewise_models.cpp, "The goal's rows");
    // a goal farther off gets no row at this rung. Every point
    // of such a ring lies within 3/4 of the radius of some chart's centre, so a root there whose certificate needs
    // that accuracy has it from a model, and does not go to the finisher, which costs the input's terms a root.
    // Under divisor_half_charts a point of such a ring lies within 0.85 of the radius of a centre, not 3/4: the rule
    // still takes 3/4, so a root farther than that from every centre (at most about 3% of the ring's area) may go to
    // the finisher. Needs middle_divisor and a goal (model_goal_bits). On in the maintained recipe.
    bool divisor_goal_rows = false;
    // Half as many charts on a ring that takes another divisor: S the least power of two at or above 2 pi gamma / R
    // there, for 4 pi gamma / R (model_stream). Such a ring is thin (8 R <= gamma), so S is at least 64 after the
    // halving. angular_grid proves the fraction of R about the centres that covers the ring, as on every ring (at most
    // (4/9 + (13/12)/4)^(1/2) < 0.85 with the curvature, for 0.72), and the proposal disc follows it; the
    // certificates do not use the density. A round at this density misses roots the full density finds, more as
    // the degree grows (on random inputs none at the full density; 9, 15 and 40 at degrees 32,768, 65,537 and
    // 131,072 on one family), and the search and the places find them on the whole input. On in the maintained
    // recipe (24 November 2026, with finisher_round_end_whole). Auto's admission estimate counts the full density, as
    // it counts a ring's rows to their cap whichever divisor the ring takes.
    bool divisor_half_charts = false;
    // The goal divisor_goal_rows works toward, in bits: the state sets it on each round's models from the call's
    // options; 0 where there is none (a direct caller of the models), and then no row is added.
    uint64_t model_goal_bits = 0;
    // The fewest terms a ring's band has for divisor_goal_rows to act on it, where the finisher's binary64 tier is
    // the alternative (the state sets 0 where it is not: a goal above goal_rows_tier_bits, or no tier). The rows spare the
    // tier the roots they bring to the goal, and the tier costs a root the terms it reads, a ring's band where the
    // band is the polynomial; the rows cost a root the same at every degree. Measured on coefficients of one size at
    // a 53-bit goal, in turn on one CPU (22 November 2026), without the rows and with them: 1.62 s and 1.78 s at
    // degree 4,096, 7.50 s and 7.60 s at 16,384, 42.3 s and 33.4 s at 65,536. The rows cost 50 to 55 microseconds a
    // root; the tier 4.6 ns a term a root on the 71% of the roots the rows spare it: equal at 16,500 terms. A cost
    // that moves (the rows' with the charts a root, the tier's with its kernel) moves this with it.
    slong goal_rows_min_terms = 16384;
    // A study (piecewise_clusters.cpp): at a round's end, the roots the round left are finished on
    // the input itself where that costs less than the round did, in three parts that can be switched apart: the
    // search for the roots no candidate owns (cluster_search), a model of the input at each place it finds
    // (cluster_places: input_jet_model, a short Taylor jet of the whole polynomial on a small disc, at its own
    // precision, given to the same proposals, polish and certificates as a ring's models), and one at each owned
    // root without its certificate (cluster_owned). With the three off no counter and no answer changes.
    // cluster_places is on in the maintained recipe (23 November 2026, with finisher_smaller_rectangle and
    // search_polygon_starts); the other two are off everywhere.
    bool cluster_search = false, cluster_places = false, cluster_owned = false;
    // On a wholly unowned counted source disk, try smaller source jets before rebuilding the rings.
    bool counted_parent_recenter = false;
    // The same study: the cohort at a round's end (finisher_round_end) may spend the round's whole counted work,
    // not its models' alone. The cohort's ball path is all or none within its budget; what it is weighed against
    // is the next round, which costs at least what this one did, charts and certificates included. On in the
    // maintained recipe (24 November 2026, with divisor_half_charts, which halves the models' work: at a 100-bit goal
    // a degree-769 input's cohort then stopped after four evaluations and the solve took a second rung for it).
    bool finisher_round_end_whole = false;
    // The same study: the order of the source finisher's ball certificate. One everywhere, the certificate as it
    // was: the value and the derivative on a disc of the goal's size with the second derivative's bound. Above
    // one, a root that certificate refuses for its remainder is tried on a model of this order on the same disc
    // (PiecewiseFinisherSource::certify).
    slong finisher_jet_order = 1;
    // The same study: a root that the source finisher's ball certificate refuses for its remainder is tried on the
    // same value and derivative with a smaller rectangle, on which the remainder (of order 2 in the distance) is
    // no obstacle (PiecewiseFinisherSource::certify_smaller). No further evaluation of the input. On in the
    // maintained recipe.
    bool finisher_smaller_rectangle = false;
    // The same study: a run of the search for missing roots (seed_missing_roots) that its budget cuts off while
    // points are still moving keeps those points, and its next run starts from them and not from the circle
    // outside every root. Without it such a run's work is lost (deflation_early_share's note). Off everywhere.
    bool search_resume = false;
    // The same study: where the search for missing roots runs on a share of the round's work (deflation_early_share)
    // and its last run was cut off by that budget, the share doubles for each run cut off in a row, up to the whole
    // allowance: a search that would succeed gets its sweeps within a round or two, and one that finds nothing costs
    // at most about the round's work before its runs are short again. Off everywhere.
    bool search_share_growth = false;
    // The same study: the search for missing roots starts the free points it does not resume on the circles of the
    // input's Newton polygon, as many on each as roots are missing there (piecewise_search_starts.hpp), and not on
    // one circle at twice Fujiwara's bound, which lies as far out as the largest root allows: on a resultant of
    // degree 769 with three roots of modulus 2^42 to 2^48 its points start at 10^15 and never reach the 766 near 1
    // (probe 1 of 23 November 2026). On in the maintained recipe.
    bool search_polygon_starts = false;
    // Private experiment: once every root is owned, a model-limited
    // escalation skips the doubled rung unless enough of this round's
    // model-remainder refusals would pass there (round_shortfall_log2).
    // Building the doubled rung costs c(2m) for every refused root and then
    // c(4m) for those it cannot finish; skipping costs c(4m) for all. So the
    // doubled rung pays only if the fraction it finishes exceeds c(2m)/c(4m),
    // taken as the ratio of the two rungs' arithmetic precisions
    // (2 model bits + goal bits + 64 guard bits, as the ladder sets them).
    // At most one rung is skipped per round.
    bool predicted_refinement = false;
    // Price skipping one intermediate model round with an incomplete singleton population.
    bool price_partial_refinement = false;
    // Leave piecewise for a global recipe once its counted work exceeds the
    // predicted cost of a global solve: regime_exit_units complex coefficient
    // operations (set by the prepared state from the whole input:
    // initial_sweep_allowance sweeps of degree x (degree + support), the
    // global recipes' minimum budget, as in auto_selection.cpp), at one of
    // two prices. No clock is read: the rule gives the same answer on a
    // loaded machine and an idle one. Checked before every work unit; the
    // owner of the state performs the handoff.
    //
    // regime_exit_estimate > 0 (Auto: the selector chose this route because
    // its estimate of piecewise's work, that many operations, is below the
    // budget): the state leaves once its counted work exceeds what the
    // estimate predicts (estimate_operation_overhead binary64 operations
    // each) plus the whole budget at its own price, a binary64 operation
    // each (the global sweeps begin in binary64). The overhead factor is a
    // measured calibration, not a universal upper bound. A solve within
    // that predicted allowance does not leave; an overrun is compared with
    // the global minimum budget. Work between checks can overshoot the
    // threshold, so this rule alone gives no whole-call overhead guarantee.
    //
    // The caller asked for piecewise (caller_method): the session asks the
    // selector as Auto would, and where it would choose piecewise the state
    // takes its estimate and leaves exactly as Auto's route does (above).
    // Where it would not, the state leaves once its counted work exceeds the
    // global route's minimum budget at a binary64 operation each: the
    // estimate's term is zero, the budget's price the same. Priced instead at
    // the state's own counted work per model-construction unit (as below), far
    // more, the budget would let a forced solve leave only far outside its
    // regime. History: docs/code-history-20261021.md, piecewise_roots.hpp 3.
    //
    // Otherwise (neither an estimate nor the caller's method: a direct caller
    // of the state, such as the piecewise worker or a test; the real-only
    // route's axis attempt has no regime exit, configure()): each operation at
    // this state's own counted work per model-construction unit.
    bool regime_exit = false;
    // Leave as at the regime exit at the end of a round, from the second on, that covered no root the round before
    // it had not (2 December 2026). Set by Auto's dispatch where the selector chose piecewise (complex_query.cpp), and
    // inherited by a split input's factor states; never by the forced method. Measured on 557 solves before it was
    // written: 130 ran piecewise rounds; the 7 that gave up stalled from round 2 or 3 on and spent most of their
    // attempt after it, and none of the 123 that finished had such a round (only 10 of them ran a second round). A
    // stalled round is also where deflated discovery seeds missing roots for the next round (seed_round_discovery):
    // this exit comes first, so the seeds of the stalled round are not tried.
    bool stall_exit = false;
    bool caller_method = false;
    // Both counts of operations, exact (saturating at 2^64 - 1).
    uint64_t regime_exit_units = 0, regime_exit_estimate = 0;
    // Seed the roots a round left undiscovered when it owned no new root or
    // when every owned root already meets the goal, the owned roots being the
    // majority: with every owned root held, (degree - owned) free points iterate on the
    // source by Aberth's correction, which is Newton's step on the source
    // divided by the held roots, so a free point cannot settle on a root
    // already owned. The converged points join the carried pool and the next
    // round certifies them. Without it, discovery rests on the first round's
    // binary64 proposals: in a cluster below their residual floor several
    // proposals stop at one spot, Newton polishing may send two to one root,
    // and a chart that cannot count its roots never proposes again
    // (clustered Mahler polynomials).
    // History: docs/code-history-20261021.md, piecewise_roots.hpp 4.
    bool deflated_discovery = false;
    // When a round's deflated discovery has seeded missing roots and a discovery recovery (a round that starts
    // every chart's discovery again) is due as well, the recovery waits one round: the seeds are polished and
    // certified first, and the recovery follows only if roots are still missing after it.
    bool seeds_before_recovery = false;
    // Begin with the certificate attempt the global recipes begin with
    // (machine_newton_cover, its binary64 packet only), on the squarefree
    // nonzero part, before any model is built. The prepared state makes it
    // once; refused, piecewise runs as without it. Set by the session when
    // the selector's cost comparison says so (auto_selection.cpp); a forced
    // piecewise solve does not make it.
    bool certificate_attempt = false;
    // What piecewise is predicted to cost on this input, in the selector's operations (its admission estimate,
    // auto_selection.cpp): the attempt before it may spend no more (machine_newton_cover's fallback_operations).
    // Zero: the global recipes' minimum budget.
    uint64_t certificate_attempt_fallback = 0;
    // The most points that attempt's compensated tier may pass on to the ball certificate before the attempt ends
    // (machine_newton_cover's pass_limit). Zero: no limit. Set where a kernel variant's prices, and not the
    // reference's, put the attempt first (AutoSelection::attempt_pass_limit).
    uint64_t certificate_attempt_pass_limit = 0;
    // The kernel variant whose prices put that attempt first (AutoSelection::attempt_prices). Where it is not the
    // reference, the attempt's packet is charged at that variant's price (machine_newton_cover's packet_prices):
    // the allowance is piecewise's estimate, which those prices were weighed against.
    KernelVariant certificate_attempt_prices = KernelVariant::Reference;
    // Qualified singleton guard optimization; false retains the private control.
    // Refusals use value/slope first; successful proofs keep the complete jet.
    bool lazy_guard_jet = false;
    // Search covered interior disks with a geometric buffer. Inadequate models
    // are strengthened before a deferred full-chart discovery retry.
    bool interior_proposals = false;
    // A chart whose disk holds no root of its polynomial (Pellet's test after
    // root-squaring steps, chart_excluded) runs no proposal iteration.
    bool chart_exclusion = false;
    // Private experiment: counted singleton coverage makes unowned discovery
    // seeds unnecessary. Preserve them for partial/cluster ownership states.
    bool owned_only_after_discovery = false;
    // Drop a carried candidate for good once its polished point is retired as a copy of a root already held:
    // inside a certified root's guard, inside the one-root region another candidate owns, inside an earlier
    // seed's guard, or certified onto a published region. A candidate that owns something is never dropped. The
    // stored position of such a copy lies outside those regions, so needed_candidate keeps selecting it: without
    // this it is polished again, at each round's working precision, in every chart that holds it, round after
    // round, and retired each time. Candidates only propose, and a solve completes only when the certified counts
    // sum to the degree, so dropping one cannot make an answer wrong; a dropped point might have led to another
    // root at a later rung, and deflated discovery is the search for a root that no candidate leads to. Measured
    // on 12 November 2026: about 13,300 such copies in a degree-16,384 input with a planted eight-root cluster
    // were most of its 500 s.
    bool drop_held_copies = false;
    // Owned private diagnostic callback. Must not throw, re-enter or retain the
    // borrowed statistics reference. It does not participate in scheduling.
    std::function<void(const PiecewiseRootStatistics &, const char *)> observe;
    std::function<void(const PiecewiseCandidateEvent &)> observe_candidate;
    std::function<void(const PiecewiseSelectionEvent &)> observe_selection;
    std::function<void(PiecewisePopulationSnapshot)> observe_population;
    std::function<void(const PiecewisePolishEvent &)> observe_polish;
    // Read-only borrowed batches; an observer must own any retained copies.
    std::function<void(const RootModel &, const RootVector &, slong, const cps_options &, slong)> observe_polish_batch;
    std::function<void(const RootModel &, const Root &, const ComplexBall &, const cps_options &, slong)> observe_owned_refinement;
    // Read-only cost diagnostics; observation never supplies a decision.
    std::function<void(const PiecewiseFinisherEvent &, const char *)> observe_finisher;
    // Read-only borrows valid only during the callback. An observer retaining
    // a model/point must copy it; the model's error envelope owns its source.
    std::function<void(const RootModel &, const ComplexBall &, const cps_options &, slong, bool)> observe_guard;
    std::function<void(const RootModel &, const ComplexBall &, const cps_options &, slong, bool, int, bool)> observe_certificate;
    bool snapshot_discovery = false, snapshot_rounds = false;
    // Private diagnostics own every retained value. Callbacks must not re-enter
    // or mutate this solve. No snapshot state participates in numerical policy.
    uint64_t diagnostic_source_id = 0, diagnostic_multiplicity = 1;
    std::function<bool()> snapshot_due;
    std::function<void(PiecewiseRootSnapshot)> observe_snapshot;
    std::function<void(const PiecewiseTransformEvent &)> observe_transform;
    std::function<bool(const PiecewiseTransformEvent &)> want_transform;
    std::function<void(PiecewiseTransformCapture)> capture_transform;
    // After a failed cubic counted certificate, try the full local-model jet
    // unless its existing tail bound excludes every omitted dominant order.
    // The source Rouche predicate, not this work choice, proves the rectangle.
    // Appended to preserve existing aggregate initializers for the scratch cap.
    bool counted_cluster_certificate = false;
    // The query router supplies a small-factor solve only for the original coefficient input, or for each
    // square-free factor that it sends to piecewise where the input was split (prepared_piecewise.cpp).
    PiecewiseResidualFinisher residual_finisher = nullptr;
};
// Qualified standalone recipe. Numerical proposals still require original-source
// certificates. Source finishing is admitted by measured construction cost;
// extra escalation, external FFTs and detailed timers stay opt-in. This does not
// change public automatic algorithm admission.
// The model bits a state starts with, and its first working precision for a
// goal: the ladder's base rung (piecewise_rung_precision). A precision cap below it is refused before any work;
// the router reads this so it does not send such a query to piecewise (queue item 3.2).
inline constexpr slong piecewise_initial_model_bits = 16;
// The largest goal, in bits, that the finisher's binary64 tier is taken to certify, for the goal's rows' least band
// (PiecewiseRootConfig::goal_rows_min_terms): above it the rows act on every band. The tier's bounds are those of
// two-word arithmetic and give out well before its nominal 106 bits. Measured on coefficients of one size at
// degree 4,096, in turn on one CPU (22 November 2026): the tier proved 4,082 of 4,085 roots asked at a goal of 76
// bits, 3,762 of 4,140 at 84 and none of 8,268 at 92; and the solve without the rows and with them on every band
// took 1.75 s and 2.07 s at 76 bits, 2.36 s and 2.34 s at 84, 4.33 s (two rounds) and 2.63 s at 92.
inline constexpr uint64_t goal_rows_tier_bits = 84;
// The arithmetic precision of the rung that works with models of `model_bits` toward a goal of `goal_bits`.
//
// The ladder's precision is 2 x model bits + goal bits + 64: what the rung's numbers must carry, and 64 guard
// bits for the rounding of the rows, the transform and the certificates' jets. A ball of p bits costs by the
// words it fills, ceil(p / 64), so that guard can cost a word more than a smaller one would: the first rung of
// a 53-bit goal is 32 + 53 + 64 = 149 bits, three words, where two words leave a guard of 43.
//
// The rule, for the first rung alone (the rung of piecewise_initial_model_bits): the ladder's precision, or,
// where that is fewer bits, the fewest whole words that leave piecewise_first_guard_bits of guard. So never more
// bits than the ladder's, and nothing that sizes itself by the precision grows (the fixed-point transform takes
// its words from the precision and its length: FixedTransform::limbs_for); and a word fewer exactly where the
// goal's bits modulo 64 are from 33 to 56 (53 and 100 among them). Every later rung keeps the ladder's precision.
//
// Why the first rung alone, and why 40 bits, measured on the corpus's forced-piecewise list (675 inputs) and a
// hard panel (67) by counted work, 22 November 2026: the first rung a word shorter costs 0.91 to 0.93 of the
// ladder's work at goals of 53 to 64 bits and 0.95 to 0.97 at 100, no completion lost and no large input a round
// more; with a guard of 36 or 32 bits inputs of degree 8 take a round more. A later rung a word shorter (a least
// guard of 40 at a 20-bit goal, of 24 at 100) costs a round on large inputs with planted clusters, whose last
// rung then no longer finishes. The first rung's work is models of 16 bits; the roots that need more guard are
// finished at later rungs.
inline constexpr slong piecewise_guard_bits = 64;
inline constexpr slong piecewise_first_guard_bits = 40;
inline slong piecewise_rung_precision(uint64_t goal_bits, slong model_bits) {
    const slong carried = resources::precision_sum(resources::precision_product(model_bits, 2), goal_bits);
    const slong ladder = std::max<slong>(128, resources::precision_sum(carried, piecewise_guard_bits));
    if (model_bits != piecewise_initial_model_bits) return ladder;
    const slong whole = resources::whole_limbs(resources::precision_sum(carried, piecewise_first_guard_bits));
    return std::max<slong>(128, std::min(ladder, whole));
}
inline slong piecewise_start_precision(uint64_t goal_bits, slong model_bits = piecewise_initial_model_bits) {
    return piecewise_rung_precision(goal_bits, model_bits);
}
inline PiecewiseRootConfig maintained_piecewise_config() {
    PiecewiseRootConfig config;
    config.reuse_guards = config.reuse_polish = true;
    config.counted_cluster_certificate = true;
    config.conjugate_symmetry = config.recover_discovery = config.blocked_polish = true;
    config.durable_ownership = true;
    config.local_band_error = config.aligned_polish = true;
    config.source_finisher = true;
    config.deflation_early_share = true;
    config.finisher_preparation_measured = true;
    config.finisher_binary64 = true;
    config.finisher_windows = true;
    config.finisher_round_end = true;
    config.fixed_fft = true;
    config.owned_only_after_discovery = true;
    config.adaptive_taylor = config.interior_proposals = true;
    config.middle_divisor = config.divisor_goal_rows = true;
    config.chart_exclusion = true;
    config.lazy_guard_jet = config.reuse_polish_bound = true;
    config.power_composition = true;
    config.predicted_refinement = true;
    config.price_partial_refinement = true;
    config.regime_exit = true;
    config.deflated_discovery = true;
    config.seeds_before_recovery = true;
    config.drop_held_copies = true;
    // The cluster recipe (23 November 2026): a model of the input at each place the search for missing roots
    // leaves, the finisher's smaller rectangle, and the search started on the Newton polygon's circles. The three
    // together; each of the first two alone was slower on a route the gate times.
    config.cluster_places = config.finisher_smaller_rectangle = config.search_polygon_starts = true;
    // Half the charts on the rings that take another divisor (24 November 2026), with the round's whole work for the
    // cohort at its end, which the halved models' work would otherwise starve at high goals, and a quarter of a round
    // that halved charts for the search's early share, which the eighth would cut off at low goals.
    config.divisor_half_charts = config.finisher_round_end_whole = true;
    config.deflation_share_follows_density = true;
    return config;
}
} // namespace certpolysolve::detail
