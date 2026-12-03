#include "solve/policies.hpp"
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include <certpolysolve/certpolysolve.hpp>
#include "address_space_cap.hpp"
#include "solve/auto_selection.hpp"
#include "solve/prepared_piecewise.hpp"
#include "numeric/evaluate/disk_sparse_polynomial_evaluator.hpp"
#include "exact_winding_api.hpp"
#include "core/heuristics.hpp"
#include "internal.hpp"
#include "methods/piecewise/piecewise_admission.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "core/wide_int.hpp"
#include <cmath>
#include <limits>
#include <numbers>
#include <iostream>
#include <string>

namespace d = certpolysolve::detail;
using namespace reference;

namespace {
bool negative_sign(int index) {
    return ((index * 2654435761u) >> 7) & 1u;
}

// A flat envelope: |c_j| ~ 1/sqrt(j!), with deterministic signs. Its roots
// spread over a disk that grows like sqrt(degree), the regime of the
// flat/elliptic/hyperbolic families where piecewise is the fast method.
// Encode each signed power of two directly as a mantissa and binary exponent.
certpolysolve::Polynomial flat(int degree, unsigned stride = 1) {
    certpolysolve::Polynomial p;
    for (int j = 0; j <= degree; ++j) {
        const auto exponent = -std::llround(0.5 * std::lgamma(j + 1.0) / std::log(2.0));
        const char *significand = negative_sign(j) ? "-1@" : "1@";
        p.set(static_cast<uint64_t>(j) * stride, certpolysolve::Number(significand + std::to_string(exponent)));
    }
    require(p.ok(), "could not encode the exact flat fixture");
    return p;
}

// Coefficients +1 and -1 with the same deterministic signs: the envelope of a random dense polynomial, whose roots
// lie near the unit circle and whose piecewise estimate grows like the degree.
certpolysolve::Polynomial unit_signs(int degree) {
    certpolysolve::Polynomial p;
    for (int j = 0; j <= degree; ++j)
        p.set(static_cast<uint64_t>(j), negative_sign(j) ? -1 : 1);
    require(p.ok(), "could not encode the exact unit-sign fixture");
    return p;
}

// Counts the offers a piecewise state makes to its small-factor finisher, and publishes nothing.
uint64_t finisher_offers = 0;
d::PiecewiseResidualResult counting_finisher(const d::DensePolynomial &, std::vector<d::Root> &, const d::RootIndex &,
                                             const cps_options &, uint64_t, uint64_t) {
    ++finisher_offers;
    return {};
}

cps_options approximation() {
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    return options;
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        // Queries outside the explicit methods keep the D5 route.
        {
            const auto input = flat(24);
            auto options = approximation();
            options.real_only = true;
            require(d::select_auto_route(certpolysolve::detail::dense(*input.get()), options).route == d::AutoRoute::D5,
                    "real-only query left the D5 route");
            // The cluster-radius goal is routed like an accuracy goal since
            // 1 October 2026; a real-only cluster query keeps D5.
            options = approximation();
            options.goal = CPS_CLUSTER_RADIUS;
            require(d::select_auto_route(certpolysolve::detail::dense(*input.get()), options).route == d::AutoRoute::Secular,
                    "cluster-radius query did not use the maintained recipes");
            options.real_only = true;
            require(d::select_auto_route(certpolysolve::detail::dense(*input.get()), options).route == d::AutoRoute::D5,
                    "real-only cluster-radius query left the D5 route");
            certpolysolve::Polynomial uncertain;
            uncertain.set(0, certpolysolve::ball(certpolysolve::Number("1"), certpolysolve::Number("1/1024")))
                .set(1, certpolysolve::ball(certpolysolve::Number("0"), certpolysolve::Number("0")))
                .set(2, certpolysolve::ball(certpolysolve::Number("1"), certpolysolve::Number("0")));
            require(uncertain.ok(), "the uncertain input recorded a bad value");
            require(d::select_auto_route(certpolysolve::detail::dense(*uncertain.get()), approximation()).route == d::AutoRoute::D5,
                    "uncertain coefficients left the D5 route");
        }
        // Moderate degree: the global methods' budget is cheaper than
        // piecewise's estimated model and local work.
        require(d::select_auto_route(certpolysolve::detail::dense(*flat(256).get()), approximation()).route ==
                    d::AutoRoute::Secular,
                "degree-256 flat input did not use secular");
        // A power composite q(x^2): piecewise refuses it, secular reduces it.
        {
            const auto composite = flat(64, 2);
            require(d::select_auto_route(certpolysolve::detail::dense(*composite.get()), approximation()).route ==
                        d::AutoRoute::Secular,
                    "power composite was routed to piecewise");
        }
        // Large flat degree: piecewise's estimate falls below the global
        // stage's minimum sweep budget.
        const auto large = d::select_auto_route(certpolysolve::detail::dense(*flat(8192).get()), approximation());
        require(large.route == d::AutoRoute::Piecewise, "degree-8192 flat input did not use piecewise");
        // A precision cap below piecewise's first working precision (its
        // ladder's base rung for the goal) is not routed to piecewise, which
        // would refuse it before any work (queue item 3.2).
        {
            auto capped = approximation();
            capped.max_work_bits = static_cast<uint64_t>(d::piecewise_start_precision(capped.bits)) - 1;
            const auto below = d::select_auto_route(certpolysolve::detail::dense(*flat(8192).get()), capped);
            require(below.route == d::AutoRoute::Secular &&
                        std::string(below.reason) == "precision-cap-below-piecewise-start",
                    "a precision cap below piecewise's start was routed to piecewise");
            capped.max_work_bits += 1;
            require(d::select_auto_route(certpolysolve::detail::dense(*flat(8192).get()), capped).route == d::AutoRoute::Piecewise,
                    "a precision cap at piecewise's start was refused");
        }
        // The piecewise estimate walks one ring per octave of the root window,
        // whatever the degree: about 1.6e9 rings for x^3 + 2^(2^30 + 6) x - 1.
        // The selector stops it once it passes the global sweep budget. (It
        // ran for minutes and then failed to allocate; Auto returned an error
        // on an input secular solves in three work units.)
        uint64_t wide_ns = 0;
        {
            const AddressSpaceCap cap(4ull << 30);
            certpolysolve::Polynomial wide;
            wide.set(0, certpolysolve::Number("-1")).set(1, certpolysolve::Number("1@1073741830")).set(3, certpolysolve::Number("1"));
            require(wide.ok(), "the wide input recorded a bad value");
            const auto options = approximation();
            const auto selection = d::select_auto_route(certpolysolve::detail::dense(*wide.get()), options);
            wide_ns = selection.elapsed_ns;
            require(selection.route == d::AutoRoute::Secular, "a wide root window was not routed to secular");
            d::PiecewiseAdmissionPolicy capped;
            capped.maximum_envelope_bend = capped.maximum_work_ratio = std::nullopt;
            capped.maximum_global_sweeps = d::heuristics::initial_sweep_allowance;
            const auto admission = d::admit_piecewise(certpolysolve::detail::dense(*wide.get()), options, capped);
            require(!admission.selected && std::string(admission.reason) == "estimate_above_global_sweeps",
                    "the estimate of a wide root window was not stopped at the sweep budget");
            certpolysolve::Options query;
            query.goal = certpolysolve::Goal::approximation();
            const auto solved = certpolysolve::solve(wide, query);
            require(solved.goal_met() && solved.roots().size() == 3, "Auto did not solve the wide input");
        }
        // The cap changes no decision: the capped admission selects exactly
        // when the full estimate satisfies the selector's inequality, on
        // inputs on both sides of it.
        for (const int degree : {16, 256, 1024, 8192}) {
            const auto input = flat(degree);
            const auto options = approximation();
            d::PiecewiseAdmissionPolicy lifted;
            lifted.maximum_envelope_bend = lifted.maximum_work_ratio = std::nullopt;
            const auto full = d::admit_piecewise(certpolysolve::detail::dense(*input.get()), options, lifted);
            // Below the budget: the work under budget sweeps of degree x (degree + support) operations each.
            const auto budget = d::heuristics::initial_sweep_allowance;
            const bool below = full.selected && full.work < budget * full.degree * (full.degree + full.support);
            lifted.maximum_global_sweeps = budget;
            require(d::admit_piecewise(certpolysolve::detail::dense(*input.get()), options, lifted).selected == below,
                    "the sweep cap changed a piecewise selection");
            require((d::select_auto_route(certpolysolve::detail::dense(*input.get()), options).route == d::AutoRoute::Piecewise) == below,
                    "the selector no longer follows the sweep budget");
        }
        // The certificate attempt before piecewise. Its cost: the binary64 packet's 32 sweeps, and its
        // certificates. A dense polynomial's are the compensated tier's, one evaluation a point with its bounds at
        // compensated_certificate_coefficient_weight operations a coefficient; a sparse one's are the ball
        // certificate's, two evaluations of value and slope at 17 operations a term and the terms' powers
        // (heuristics.hpp). Counted exactly at one point (certificate_attempt_point_operations).
        {
            // Degree 3,200 is past the interaction tree's crossover: the
            // packet's sweep is an evaluation of 3,201 terms and twelve levels
            // of the tree at each point.
            const uint64_t dense = d::heuristics::certificate_attempt_point_operations(3200, 3201);
            const uint64_t level = d::heuristics::machine_tree_level_weight;
            const uint64_t dense_expected =
                32 * (3201 + level * 12) + d::heuristics::compensated_certificate_coefficient_weight * 3201;
            // A sparse source's passes also build its terms' powers: nine
            // terms of degree 6,400 at exponents 0, 800, ..., 6,400 (gaps of
            // 800 = 0b1100100000, so the plan's products depend only on it).
            std::vector<slong> exponents;
            for (slong e = 0; e <= 6400; e += 800) exponents.push_back(e);
            const auto products = d::DiskSparsePolynomialEvaluator::plan(exponents).multiplications;
            const uint64_t sparse = d::heuristics::certificate_attempt_point_operations(6400, 9, products);
            // Its packet evaluates the nine terms at ten operations each.
            const uint64_t packet = 32 * (10 * 9 + level * 13);
            const uint64_t passes = 2 * (2 * 17 * 9 + 70 * products);
            require(dense == dense_expected && products > 0 && sparse == packet + passes,
                    "the attempt's cost is not the packet plus its certificates");
            // Two terms are not a sparse source for the certificates (the callers' rule), whatever the degree; three
            // terms in degree 12 are.
            require(d::heuristics::certificate_attempt_point_operations(4096, 2) ==
                            d::heuristics::machine_packet_point_operations(4096, 2) +
                                d::heuristics::compensated_certificate_coefficient_weight * 4097 &&
                        d::heuristics::certificate_attempt_point_operations(12, 3) ==
                            d::heuristics::machine_packet_point_operations(12, 3) + 2 * 2 * 17 * 3,
                    "the attempt's certificates are not priced by the tier that asks first");
            // Below the tree's crossover a dense packet sweep is one global sweep: an evaluation of 1,001 terms and
            // 999 interactions at a point.
            require(d::heuristics::machine_packet_point_operations(1000, 1001) == 32 * 2000,
                    "a direct packet sweep is not priced as a global sweep");
            // The order rule: the attempt first exactly when piecewise's
            // estimate is at least the golden ratio times that cost, on
            // inputs on both sides of it. The flat envelopes' estimates are
            // several times the attempt's cost through degree 16,384;
            // the unit coefficients' estimate falls below the golden ratio
            // times the cost between degree 8,192 and 16,384.
            //
            // The price is the reference's on every CPU first; where that leaves piecewise first and the kernels run
            // a variant, the variant's (heuristics::AttemptPrices; dev/docs/instruction-set-prices-20261117.md).
            // So the rule is checked under each variant this machine runs, and under the pin that holds the prices
            // at the reference's while the kernels run the variant. The unit coefficients of degree 65,536 are
            // there so that the AVX2 prices too have a fixture on each side.
            struct Prices {
                d::KernelVariant kernels;
                bool pinned;
            };
            std::vector<Prices> price_cases = {{d::KernelVariant::Reference, false}};
            if (d::kernel_variant_available(d::KernelVariant::Avx2Fma)) {
                price_cases.push_back({d::KernelVariant::Avx2Fma, false});
                price_cases.push_back({d::KernelVariant::Avx2Fma, true});
            }
            struct Fixture {
                d::DensePolynomial dense;
                d::PiecewiseAdmission admission;
            };
            std::vector<Fixture> fixtures;
            for (const auto &input :
                 {flat(2048), flat(4096), flat(8192), flat(16384), unit_signs(8192), unit_signs(16384), unit_signs(65536)}) {
                d::PiecewiseAdmissionPolicy lifted;
                lifted.maximum_envelope_bend = lifted.maximum_work_ratio = std::nullopt;
                lifted.maximum_global_sweeps = d::heuristics::initial_sweep_allowance;
                auto dense = certpolysolve::detail::dense(*input.get());
                auto admission = d::admit_piecewise(dense, approximation(), lifted);
                fixtures.push_back({std::move(dense), std::move(admission)});
            }
            const d::KernelVariant kernels_before = d::kernel_variant();
            const bool pin_before = d::set_reference_prices(false);
            for (const Prices &prices : price_cases) {
                d::set_kernel_variant(prices.kernels);
                d::set_reference_prices(prices.pinned);
                const bool variant_prices = prices.kernels == d::KernelVariant::Avx2Fma && !prices.pinned;
                bool first = false, later = false, by_variant = false;
                for (const Fixture &fixture : fixtures) {
                    const auto &admission = fixture.admission;
                    const auto selection = d::select_auto_route(fixture.dense, approximation());
                    require(admission.selected == (selection.route == d::AutoRoute::Piecewise),
                            "the selector does not follow piecewise's admission");
                    if (!admission.selected) {
                        require(!selection.attempt_first, "an attempt before piecewise without piecewise");
                        continue;
                    }
                    // The rule restated exactly: in global sweeps the estimate W is work / (n (n + s)) and the
                    // attempt's cost A is its operations at a point over n + s, so W >= phi A is x >= phi for
                    // x = work / (A' n), A' those operations; and for x > 0 that is x^2 >= x + 1 (phi is the positive
                    // root of x^2 - x - 1): work^2 >= work A' n + (A' n)^2, in 128 bits. With a table's price in
                    // quarters of an operation, x = 4 work / (quarters n).
                    const d::uint128 work = admission.work;
                    const d::uint128 attempt =
                        d::uint128{d::heuristics::certificate_attempt_point_operations(admission.degree, admission.support)} *
                        admission.degree;
                    const bool reference = work * work >= work * attempt + attempt * attempt;
                    const auto first_at = [&](const d::heuristics::AttemptPrices &table) {
                        const d::uint128 scaled = work * d::heuristics::attempt_price_quarters;
                        const d::uint128 quarters =
                            d::uint128{d::heuristics::certificate_attempt_point_quarters(table, admission.degree,
                                                                                         admission.support)} *
                            admission.degree;
                        return scaled * scaled >= scaled * quarters + quarters * quarters;
                    };
                    require(first_at(d::heuristics::reference_attempt_prices) == reference,
                            "the reference table does not decide as the price before the tables did");
                    const bool variant = first_at(d::heuristics::avx2_fma_attempt_prices);
                    require(!reference || variant, "the variant's prices leave out an input the reference's take");
                    const bool expected = reference || (variant_prices && variant);
                    const bool decided_by_variant = expected && !reference;
                    require(selection.attempt_first == expected, "the selector does not follow the order rule");
                    // The attempt before piecewise may spend piecewise's estimate (machine_newton_cover's budget).
                    require(selection.piecewise_operations == admission.work,
                            "the selection does not carry piecewise's estimate in operations");
                    require(std::string(selection.reason) ==
                                (decided_by_variant ? "certificate-attempt-before-piecewise-at-avx2-fma-prices"
                                 : expected         ? "certificate-attempt-before-piecewise"
                                                    : "piecewise-estimate-below-global-sweep-budget"),
                            "the selection's reason does not name the order and the prices that decided it");
                    // Only the attempt a variant's prices put first carries those prices and their pass limit.
                    require(selection.attempt_prices ==
                                    (decided_by_variant ? d::KernelVariant::Avx2Fma : d::KernelVariant::Reference) &&
                                selection.attempt_pass_limit ==
                                    (decided_by_variant ? d::heuristics::attempt_pass_limit(
                                                              d::heuristics::avx2_fma_attempt_prices, admission.degree)
                                                        : 0),
                            "the selection does not carry the prices that decided, or their pass limit");
                    (decided_by_variant ? by_variant : expected ? first : later) = true;
                }
                require(first && later, "the order rule's fixtures are all on one side of it");
                require(by_variant == variant_prices,
                        "no fixture is first under the variant's prices alone, or one is without those prices");
            }
            d::set_kernel_variant(kernels_before);
            d::set_reference_prices(pin_before);
        }
        // A goal below the default is routed as the default goal is: the
        // selector's estimate drops piecewise's upper model rungs as the goal
        // falls, while neither route's cost falls with it (auto_selection.cpp).
        // At least one fixture is one whose estimate at the lower goal would
        // have passed under the global sweep budget.
        {
            bool would_flip = false;
            for (const int degree : {256, 1024, 2048, 4096}) {
                const auto input = flat(degree);
                const auto at_default = d::select_auto_route(certpolysolve::detail::dense(*input.get()), approximation());
                for (const uint64_t bits : {10, 24}) {
                    auto options = approximation();
                    options.bits = bits;
                    const auto lower = d::select_auto_route(certpolysolve::detail::dense(*input.get()), options);
                    require(lower.route == at_default.route && lower.attempt_first == at_default.attempt_first,
                            "a goal below the default was routed differently from the default goal");
                    d::PiecewiseAdmissionPolicy lifted;
                    lifted.maximum_envelope_bend = lifted.maximum_work_ratio = std::nullopt;
                    lifted.maximum_global_sweeps = d::heuristics::initial_sweep_allowance;
                    would_flip = would_flip || (d::admit_piecewise(certpolysolve::detail::dense(*input.get()), options, lifted).selected &&
                                                at_default.route != d::AutoRoute::Piecewise);
                }
            }
            require(would_flip, "no fixture's lower-goal estimate passes the budget where the default's does not");
        }
        // End to end through the session: Auto finishes a dense polynomial of
        // degree 2,400 with coefficients 1, 2, ..., 2,401 by the attempt (it
        // would be piecewise's), and says so.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const auto input = reference::input(easy);
            auto options = approximation();
            const auto selection = d::select_auto_route(certpolysolve::detail::dense(*input.get()), options);
            require(selection.route == d::AutoRoute::Piecewise && selection.attempt_first,
                    "the easy fixture is not routed to the attempt before piecewise: it tests nothing");
            d::SessionState session(certpolysolve::detail::dense(*input.get()));
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots),
                    "Auto did not finish the easy fixture");
            require(result.diagnostics.rfind("auto-route=piecewise (certificate-attempt-before-piecewise); "
                                             "certificate attempt before piecewise: complete cover", 0) == 0,
                    "the attempt before piecewise is missing from the diagnostics");
            uint64_t total = 0;
            for (const auto &root : result.roots) total += root.count;
            require(total == 2400 && result.roots.size() == 2400 && result.statistics_v3.validation_calls == 0,
                    "the attempt before piecewise miscounted the roots");
        }
        // An input with a repeated root is prepared before it is routed, and each of its square-free factors takes
        // the route it would take as an input (1 December 2026). The easy fixture times (x - 3/2)^2: the selector's
        // own proof fails, so by itself it keeps the secular route, though the estimate passes; the session prepares
        // the input, finds that its one factor of degree 3 or more takes piecewise, and solves it there. The double
        // root comes back as one region of count and multiplicity 2, as on the secular route.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial linear{Rational(-3, 2), Rational(1)};
            const auto repeated = multiply(multiply(easy, linear), linear);
            const auto input = reference::input(repeated);
            auto options = approximation();
            const auto selection = d::select_auto_route(certpolysolve::detail::dense(*input.get()), options);
            require(selection.route == d::AutoRoute::Secular && selection.estimated &&
                        d::select_auto_route(certpolysolve::detail::dense(*input.get()), options, false).route ==
                            d::AutoRoute::Piecewise,
                    "the repeated-root fixture does not pass the estimate and fail the selector's proof");
            d::SessionState session(certpolysolve::detail::dense(*input.get()));
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots),
                    "Auto did not finish the repeated-root fixture");
            require(result.diagnostics.rfind("auto-route=piecewise (piecewise-estimate-on-square-free-factors); ", 0) == 0,
                    "the repeated-root fixture did not take piecewise by its factors");
            uint64_t total = 0, repeated_regions = 0;
            for (const auto &root : result.roots) {
                total += root.count;
                if (root.count == 2 && root.multiplicity == 2) ++repeated_regions;
                else require(root.count == 1, "a simple root of the repeated-root fixture was not isolated");
            }
            require(total == 2402 && result.roots.size() == 2401 && repeated_regions == 1,
                    "the repeated-root fixture's double root was not reported once with multiplicity 2");
            require(result.squarefree == CPS_SQUAREFREE_DISPROVED, "the repeated root was not proved");
            // The public call hands its input over as terms (a borrowed polynomial): the same route and the same
            // regions as from the coefficient list.
            {
                d::SessionState borrowed(*input.get());
                const auto again = borrowed.advance(&options);
                require(again.diagnostics == result.diagnostics && again.roots.size() == result.roots.size(),
                        "the repeated-root fixture given as terms did not take the route it takes as a coefficient list");
                for (size_t i = 0; i < again.roots.size(); ++i)
                    require(acb_equal(again.roots[i].box.value(), result.roots[i].box.value()) &&
                                again.roots[i].count == result.roots[i].count,
                            "the repeated-root fixture given as terms has other regions");
            }
            // The factor gets the certificate attempt that Auto would give it as an input, and here the attempt
            // finishes it; a forced piecewise solve of the same input makes no attempt, as before.
            for (const bool attempt : {true, false}) {
                auto config = d::maintained_piecewise_config();
                config.certificate_attempt = attempt;
                d::PreparedPiecewiseState state(certpolysolve::detail::dense(*input.get()), config);
                const auto direct = state.advance(options);
                require(direct.complete && direct.goal_met && d::disjoint(direct.roots),
                        "piecewise did not finish the repeated-root fixture");
                require(state.statistics().certificate_attempts == (attempt ? 1u : 0u) &&
                            state.statistics().certificate_attempt_finishes == (attempt ? 1u : 0u),
                        "the certificate attempt on the factor of a split input was not made once, or was made unasked");
            }
        }
        // Each factor by its own route (1 December 2026). The easy fixture times the square of x^4 + x + 3: the split
        // gives the easy factor, which takes piecewise as an input, and the quartic with multiplicity 2, which the
        // selector sends to the secular route as an input. Until this rule one factor that would not take piecewise
        // kept the whole input on the secular route. Now each is solved by its own route, and the quartic's four
        // regions count twice.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial small{Rational(3), Rational(1), Rational(0), Rational(0), Rational(1)};
            const auto input = reference::input(multiply(multiply(easy, small), small));
            auto options = approximation();
            const auto dense = certpolysolve::detail::dense(*input.get());
            require(d::select_auto_route(dense, options).route == d::AutoRoute::Secular,
                    "the selector with its proof did not keep the mixed fixture on the secular route");
            const auto preparation = d::prepare_squarefree_input(dense, options, d::maintained_piecewise_config().power_composition);
            require(preparation.factors.size() == 2, "the mixed fixture does not split into two factors");
            for (const auto &factor : preparation.factors) {
                const bool large = factor.polynomial.coefficients.size() == 2401;
                require(large ? factor.multiplicity == 1 : factor.polynomial.coefficients.size() == 5 && factor.multiplicity == 2,
                        "the mixed fixture's factors are not the easy one and the small one squared");
                require((d::select_auto_route(factor.polynomial, options, false).route == d::AutoRoute::Piecewise) == large,
                        "the mixed fixture's factors do not take piecewise and secular as inputs");
            }
            d::SessionState session(dense);
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots), "Auto did not finish the mixed fixture");
            require(result.diagnostics.rfind("auto-route=piecewise (square-free-factors-by-their-own-routes); ", 0) == 0 &&
                        result.diagnostics.find("cover by factors (1 piecewise, 1 secular)") != std::string::npos,
                    "the mixed fixture's factors were not solved by their own routes");
            uint64_t total = 0, simple = 0, doubled = 0;
            for (const auto &root : result.roots) {
                total += root.count;
                if (root.count == 1) ++simple;
                else if (root.count == 2 && root.multiplicity == 2) ++doubled;
            }
            require(total == 2408 && simple == 2400 && doubled == 4 && result.roots.size() == 2404,
                    "the mixed fixture's roots were not reported with their multiplicities");
            require(result.squarefree == CPS_SQUAREFREE_DISPROVED, "the mixed fixture's repeated roots were not proved");
        }
        // A factor in a power of x of degree 1 or 2 in y = x^k takes the closed forms and the lift, as a factor of
        // degree 1 or 2 does (2 December 2026): the easy fixture times (x^4 + 3)^2 splits by its factors. Before that
        // day such a factor sent the whole input to the secular method. x^4 + 3's four roots come back counting twice.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial x4p3{Rational(3), Rational(0), Rational(0), Rational(0), Rational(1)};
            const auto input = reference::input(multiply(multiply(easy, x4p3), x4p3));
            auto options = approximation();
            const auto dense = certpolysolve::detail::dense(*input.get());
            const auto preparation = d::prepare_squarefree_input(dense, options, d::maintained_piecewise_config().power_composition);
            bool in_power = false;
            for (const auto &factor : preparation.factors)
                in_power = in_power || (factor.power == 4 && factor.multiplicity == 2 &&
                                        factor.polynomial.coefficients.size() == 2);
            require(preparation.factors.size() == 2 && in_power,
                    "the fixture does not split into the easy factor and y + 3, y = x^4, squared");
            d::SessionState session(dense);
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots),
                    "Auto did not finish the fixture with a small factor in x^4");
            require(result.diagnostics.rfind("auto-route=piecewise (piecewise-estimate-on-square-free-factors); ", 0) == 0,
                    "the small factor in x^4 kept the whole input on the secular route");
            uint64_t total = 0, simple = 0, doubled = 0;
            for (const auto &root : result.roots) {
                total += root.count;
                if (root.count == 1) ++simple;
                else if (root.count == 2 && root.multiplicity == 2) ++doubled;
            }
            require(total == 2408 && simple == 2400 && doubled == 4 && result.roots.size() == 2404,
                    "the roots of the fixture with a small factor in x^4 were not reported with their multiplicities");
        }
        // A factor in a power of x takes the secular route as a solve of its own, and the other factors keep theirs
        // (2 December 2026). The easy fixture times the square of r(x^2), r(y) = 5y^3 + 2y^2 - 3y + 7: the split gives
        // the easy factor and r in y = x^2 with multiplicity 2. Until this rule such a factor kept the whole input on
        // the secular route; now the easy factor takes piecewise, and r(x^2)'s six roots come back counting twice.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial r_x2{Rational(7), Rational(0), Rational(-3), Rational(0), Rational(2), Rational(0), Rational(5)};
            const auto input = reference::input(multiply(multiply(easy, r_x2), r_x2));
            auto options = approximation();
            const auto dense = certpolysolve::detail::dense(*input.get());
            const auto preparation = d::prepare_squarefree_input(dense, options, d::maintained_piecewise_config().power_composition);
            bool in_power = false;
            for (const auto &factor : preparation.factors)
                in_power = in_power || (factor.power == 2 && factor.multiplicity == 2 &&
                                        factor.polynomial.coefficients.size() == 4);
            require(preparation.factors.size() == 2 && in_power,
                    "the fixture does not split into the easy factor and r(y), y = x^2, squared");
            d::SessionState session(dense);
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots),
                    "Auto did not finish the fixture with a factor in x^2");
            require(result.diagnostics.rfind("auto-route=piecewise (square-free-factors-by-their-own-routes); ", 0) == 0 &&
                        result.diagnostics.find("cover by factors (1 piecewise, 1 secular)") != std::string::npos,
                    "the factor in x^2 kept the whole input on the secular route");
            uint64_t total = 0, simple = 0, doubled = 0;
            for (const auto &root : result.roots) {
                total += root.count;
                if (root.count == 1) ++simple;
                else if (root.count == 2 && root.multiplicity == 2) ++doubled;
            }
            require(total == 2412 && simple == 2400 && doubled == 6 && result.roots.size() == 2406,
                    "the roots of the fixture with a factor in x^2 were not reported with their multiplicities");
            require(result.squarefree == CPS_SQUAREFREE_DISPROVED, "the fixture's repeated roots were not proved");
        }
        // The iteration budget bounds each solve of the classical and secular methods (2 December 2026): a split
        // input's factors are solves of their own, each with the whole budget, and the call's counters hold every
        // factor's (until then they were dropped: an input split into a piecewise and a secular factor reported no
        // sweeps). The fixture above: the easy factor by piecewise, r(y) by the secular method.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial r_x2{Rational(7), Rational(0), Rational(-3), Rational(0), Rational(2), Rational(0), Rational(5)};
            const auto input = reference::input(multiply(multiply(easy, r_x2), r_x2));
            const auto dense = certpolysolve::detail::dense(*input.get());
            auto options = approximation();
            d::SessionState free_session(dense);
            const auto free = free_session.advance(&options);
            std::cout << "split fixture: sweeps " << free.statistics_v3.candidate_sweeps << ", the largest solve's "
                      << free.progress.solve_sweeps << "\n";
            require(free.goal_met && free.statistics_v3.candidate_sweeps > 0 && free.progress.solve_sweeps > 0 &&
                        free.progress.solve_sweeps <= free.statistics_v3.candidate_sweeps,
                    "the split input's factors' sweeps were not counted");
            // A budget above every solve's own sweeps changes nothing.
            auto generous = options;
            generous.max_iterations = free.progress.solve_sweeps + 1;
            d::SessionState generous_session(dense);
            const auto same = generous_session.advance(&generous);
            require(same.goal_met && same.roots.size() == free.roots.size() &&
                        same.progress.solve_sweeps == free.progress.solve_sweeps &&
                        same.statistics_v3.candidate_sweeps == free.statistics_v3.candidate_sweeps,
                    "an iteration budget above every solve's sweeps changed the split solve");
            // A budget of one sweep: no solve makes more, and the call answers honestly.
            auto tight = options;
            tight.max_iterations = 1;
            d::SessionState tight_session(dense);
            const auto cut = tight_session.advance(&tight);
            require(cut.progress.solve_sweeps <= 1 && cut.complete,
                    "a solve of the split input made more sweeps than its budget, or the cover is not complete");
            require(cut.goal_met ? cut.termination == CPS_SUCCESS
                                 : cut.termination == CPS_WORK_LIMIT && cut.progress.stop_reason == CPS_STOP_ITERATION_BUDGET &&
                                       cut.progress.solve_sweeps == 1,
                    "the split solve under a one-sweep budget ended with another stop");
        }
        // The preparation comes before the route (1 December 2026), so an input whose own estimate fails is routed by
        // its factors all the same: the easy fixture times the square of a polynomial of degree 8, on which the
        // selector's estimate fails for the whole input, is solved by its two factors, each on its own route. A call
        // with no work to spend prepares nothing and is routed as before.
        {
            Polynomial easy(2401);
            for (size_t j = 0; j < easy.size(); ++j) easy[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial small{Rational(-5), Rational(9), Rational(3), Rational(8), Rational(-9),
                                   Rational(-4), Rational(-1), Rational(8), Rational(-9)};
            const auto input = reference::input(multiply(multiply(easy, small), small));
            auto options = approximation();
            const auto dense = certpolysolve::detail::dense(*input.get());
            require(d::select_auto_route(dense, options, false).route == d::AutoRoute::Secular,
                    "the estimate passes for the whole of the fixture whose estimate was to fail");
            {
                d::SessionState session(dense);
                const auto result = session.advance(&options);
                require(result.complete && result.goal_met && d::disjoint(result.roots),
                        "Auto did not finish the fixture whose own estimate fails");
                require(result.diagnostics.rfind("auto-route=piecewise (square-free-factors-by-their-own-routes); ", 0) == 0 &&
                            result.diagnostics.find("cover by factors (1 piecewise, 1 secular)") != std::string::npos,
                        "the fixture whose own estimate fails was not solved by its factors");
                uint64_t total = 0, simple = 0, doubled = 0;
                for (const auto &root : result.roots) {
                    total += root.count;
                    if (root.count == 1) ++simple;
                    else if (root.count == 2 && root.multiplicity == 2) ++doubled;
                }
                require(total == 2416 && simple == 2400 && doubled == 8 && result.roots.size() == 2408,
                        "the roots of the fixture whose own estimate fails were not reported with their multiplicities");
            }
            {
                auto none = options;
                none.work_units = 0;
                none.work_units_default = false; // a budget the caller set, not the call's default
                d::SessionState session(dense);
                const auto result = session.advance(&none);
                require(!result.goal_met && result.progress.work_units_this_call == 0 &&
                            result.diagnostics.rfind("auto-route=secular (global); ", 0) == 0,
                        "a call with no work to spend was not routed as before");
            }
        }
        // A split input none of whose factors takes piecewise keeps the secular route, whole, with its preparation.
        {
            Polynomial rising(41);
            for (size_t j = 0; j < rising.size(); ++j) rising[j] = Rational(static_cast<long long>(j) + 1);
            const Polynomial linear{Rational(-3, 2), Rational(1)}, quadratic{Rational(3), Rational(1), Rational(1)};
            const auto input = reference::input(multiply(multiply(multiply(rising, linear), linear),
                                                         multiply(multiply(quadratic, quadratic), quadratic)));
            auto options = approximation();
            d::SessionState session(certpolysolve::detail::dense(*input.get()));
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots) &&
                        result.diagnostics.rfind("auto-route=secular (global); ", 0) == 0 &&
                        result.squarefree == CPS_SQUAREFREE_DISPROVED,
                    "a split input with small factors did not keep the secular route");
            uint64_t total = 0;
            for (const auto &root : result.roots) total += root.count;
            require(total == 48 && result.roots.size() == 43, "the small split input's roots were not counted with their multiplicities");
        }
        // The small-factor finisher on a split input: a factor whose route Auto's dispatch chose is solved as the
        // input it would be, so a factor that takes piecewise is offered the finisher, whether it is the only such
        // factor or one of two; a factor state whose route nobody chose (a caller's piecewise) is offered none, as
        // before. A tight group of four roots near 3/10 or 7/10, which the first round leaves uncovered, makes the
        // offer; the finisher here only counts.
        {
            const auto with_group = [](Polynomial p, long long at) {
                for (int k = 0; k < 4; ++k)
                    p = multiply(p, Polynomial{-(Rational(at, 10) + Rational(k, 1 << 30)), Rational(1)});
                return p;
            };
            Polynomial rising(601), signs(601);
            for (size_t j = 0; j < rising.size(); ++j) {
                rising[j] = Rational(static_cast<long long>(j) + 1);
                signs[j] = Rational(negative_sign(static_cast<int>(j)) ? -1 : 1);
            }
            const Polynomial half{Rational(-1, 2), Rational(1)};
            const auto first = with_group(rising, 3), second = with_group(signs, 7);
            const auto lone = multiply(multiply(first, half), half);
            const auto two = multiply(multiply(first, first), second);
            auto options = approximation();
            auto config = d::maintained_piecewise_config();
            config.residual_finisher = counting_finisher;
            for (const auto *fixture : {&lone, &two}) {
                for (const bool chosen : {false, true}) {
                    const auto dense = certpolysolve::detail::dense(*reference::input(*fixture).get());
                    auto prepared = d::PreparedInput::make(dense, options, config.power_composition);
                    const auto &factors = prepared.preparation().factors;
                    require(factors.size() == 2, "the split fixture does not have two factors");
                    // Every factor of degree 3 or more to piecewise, with its own selection's estimate and limits.
                    std::vector<d::SplitFactorChoice> choices(chosen ? factors.size() : 0);
                    for (size_t i = 0; i < choices.size(); ++i) {
                        if (factors[i].polynomial.coefficients.size() <= 3) continue;
                        choices[i].selection = d::select_auto_route(factors[i].polynomial, options, false);
                        choices[i].selection.route = d::AutoRoute::Piecewise;
                    }
                    finisher_offers = 0;
                    d::PreparedPiecewiseState state(std::move(prepared), config, std::move(choices));
                    const auto result = state.advance(options);
                    require(result.complete && result.goal_met && d::disjoint(result.roots),
                            "piecewise did not finish a split fixture with a tight group");
                    require(state.statistics().prepared_factors == 2, "the split fixture does not have two factors");
                    if (chosen)
                        require(finisher_offers > 0,
                                "a factor that the dispatch sent to piecewise was not offered the small-factor finisher");
                    else
                        require(finisher_offers == 0, "a factor state whose route nobody chose was offered the small-factor finisher");
                }
            }
        }
        // End to end through the session: a complex-rotated input that D5
        // handles poorly completes on the secular route, with the route in
        // the diagnostics and every planted root accounted for.
        {
            std::vector<Complex> roots;
            const Complex unit(Rational(3, 5), Rational(4, 5));
            for (int j = 1; j <= 12; ++j)
                roots.push_back(unit * Complex(Rational(j, 4), Rational(j * j % 7 - 3, 8)));
            const auto input = reference::input(from_roots(roots));
            d::SessionState session(certpolysolve::detail::dense(*input.get()));
            auto options = approximation();
            const auto result = session.advance(&options);
            require(result.complete && result.goal_met && d::disjoint(result.roots), "selector route did not complete");
            require(result.diagnostics.rfind("auto-route=secular", 0) == 0, "route missing from diagnostics");
            uint64_t total = 0;
            for (const auto &root : result.roots) total += root.count;
            require(total == roots.size(), "selector route miscounted the roots");
            // The public entry routes through the selector too.
            d::SessionState shipped(certpolysolve::detail::dense(*input.get()));
            const auto published = shipped.advance(&options);
            require(published.diagnostics.find("auto-route=") != std::string::npos,
                    "public Auto did not take the selector's route");
        }
        // The D5 recipe's local cluster certificates (production_policy(), the recipe Auto's selector sends inexact
        // coefficients and unsupported queries to: session.cpp): repeated roots with exact preparation disabled end in
        // three Pellet-counted clusters. Driven directly, as the session drives it (until W8's S2 through a session
        // that skipped the selector).
        {
            const auto input = reference::input(from_roots({Complex(1), Complex(1), Complex(-2), Complex(-2), Complex(4)}));
            d::SolveState d5(certpolysolve::detail::dense(*input.get()), d::maintained_method_policy(CPS_METHOD_AUTO));
            cps_options options;
            options.bits = 128;
            options.max_work_bits = 128;
            options.exact_budget = 0;
            const auto result = d5.advance(&options);
            require(result.complete && !result.goal_met && result.roots.size() == 3,
                    "D5 did not recover three local clusters");
            for (const auto &root : result.roots)
                require(root.certificate.rfind("pellet", 0) == 0, "D5 local cluster lacks a Pellet count certificate");
        }
        std::cout << "auto selection: D5 for unsupported queries, secular below the piecewise estimate, piecewise at "
                     "degree 8192 ("
                  << large.elapsed_ns / 1000 << " us to decide); a root window of 1.6e9 octaves decided in "
                  << wide_ns / 1000 << " us\n";
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
