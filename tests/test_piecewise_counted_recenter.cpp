#include "counted_recenter_fixture.hpp"
#include "exact_winding_api.hpp"
#include "methods/piecewise/piecewise_radius_search.hpp"
#include "methods/piecewise/piecewise_roots.hpp"
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include <array>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <string>

namespace d = certpolysolve::detail;
namespace {
using reference::require;

std::vector<reference::Complex> planted_roots() {
    const reference::Integer divisor = reference::Integer(1) << 65;
    std::vector<reference::Complex> roots;
    for (const auto &pair : counted_recenter_fixture::numerators)
        roots.emplace_back(reference::Rational(reference::Integer(pair[0]), divisor),
                           reference::Rational(reference::Integer(pair[1]), divisor));
    return roots;
}

auto expanded_input(const std::vector<reference::Complex> &roots) {
    reference::ComplexPolynomial base{{1024}};
    for (const char c : counted_recenter_fixture::base_digits) {
        const int digit = c - '0';
        base.emplace_back(digit / 3 - 1, digit % 3 - 1);
    }
    return reference::input(reference::multiply(base, reference::from_roots(roots)));
}

// Verify exact containment in the endpoints exposed by the library. A cross
// match to a nearby rectangle would miss swapped or duplicate planted roots.
void check_goal(const cps_result &result, const std::vector<reference::Complex> &known, const cps_options &q) {
    require(result.goal_met && result.roots.size() == 2048, "degree-2048 goal was incomplete");
    std::vector<unsigned> hits(known.size());
    for (const auto &root : result.roots) {
        require(root.count == 1 && d::approximation_met(root, q.bits, q.absolute_tolerance, 256),
                "a singleton failed the requested relative width");
        std::array<reference::Rational, 4> bounds;
        for (size_t i = 0; i < 4; ++i) {
            const auto t = root.endpoints[i].text();
            bounds[i] = reference::dyadic(t.mantissa, t.exponent);
        }
        for (size_t i = 0; i < known.size(); ++i) {
            const auto &z = known[i];
            if (bounds[0] <= z.real && z.real <= bounds[1] && bounds[2] <= z.imag && z.imag <= bounds[3])
                ++hits[i];
        }
    }
    for (const auto count : hits) require(count == 1, "a planted root has an incorrect number of enclosures");
}

// Iterations: an iteration budget far above what any solve of the call needs (2 December 2026: the budget bounds
// each solve of the classical and secular methods, and the small-factor finisher, the piecewise method's own work, runs
// under it; until then a call with a budget did not get the finisher).
enum class WorkSetting { Unset, Reset, Finite, Iterations };

void public_work_setting(const certpolysolve::Polynomial &input, cps_method method, WorkSetting setting) {
    constexpr uint64_t finite_budget = 9200;
    cps_options *raw_options = nullptr;
    require(cps_options_create(&raw_options) == CPS_OK, "failed to create public options");
    std::unique_ptr<cps_options, decltype(&cps_options_destroy)> q(raw_options, cps_options_destroy);
    require(cps_options_set_method(q.get(), method) == CPS_OK &&
            cps_options_set_goal(q.get(), CPS_ROOT_APPROXIMATION) == CPS_OK &&
            cps_options_set_precision(q.get(), 53) == CPS_OK, "failed to select the public counted goal");
    if (setting != WorkSetting::Unset)
        require(cps_options_set_work_budget(q.get(), finite_budget) == CPS_OK, "finite budget rejected");
    if (setting == WorkSetting::Reset)
        require(cps_options_set_work_budget(q.get(), 0) == CPS_OK, "default budget reset rejected");
    if (setting == WorkSetting::Iterations)
        require(cps_options_set_max_iterations(q.get(), 1000000) == CPS_OK, "iteration budget rejected");
    cps_result *raw_result = nullptr;
    require(cps_solve(input.get(), q.get(), &raw_result) == CPS_OK, "public solve failed");
    std::unique_ptr<cps_result, decltype(&cps_result_destroy)> result(raw_result, cps_result_destroy);
    const std::string_view diagnostics(cps_result_diagnostics(result.get()));
    const bool recentered = diagnostics.find("counted jet checks=") != std::string_view::npos;
    const bool residual = diagnostics.find("; residual factor missing=") != std::string_view::npos;
    cps_component_progress progress{};
    require(cps_result_complete(result.get()) && cps_result_get_component(result.get(), 0, &progress) == CPS_OK,
            "missing degree-mass cover or public component");
    if (setting == WorkSetting::Finite) {
        cps_statistics work{};
        work.size = sizeof(work);
        require(cps_result_get_statistics(result.get(), &work) == CPS_OK && work.work_units <= finite_budget,
                "the finite call exceeded its public work allowance");
        // The finishers run whatever the budget (29 November 2026; until then an explicit budget turned the
        // counted-parent recentering off). Within 9,200 units forced piecewise completes through the recentering,
        // and Auto through the small-factor finisher, whose second stage starts from its first stage's last
        // proposals (also 29 November). Both stopped at the limit with 2,040 roots certified before.
        require(method == CPS_METHOD_AUTO ? residual && !recentered : recentered && !residual,
                "the finite call used an unexpected finishing method");
        check_goal(*result, planted_roots(), *q);
    } else {
        // On this exact input Auto closes the first-round deficit of 14. Forced
        // piecewise still reaches the counted-parent jet on the following round.
        require(method == CPS_METHOD_AUTO ? residual && !recentered : recentered && !residual,
                "the default and forced methods lost their respective original-source finishers");
        require(cps_result_goal_met(result.get()) && cps_result_size(result.get()) == 2048 &&
                progress.certified_count == 2048, "default work failed to preserve the complete new source goal");
        check_goal(*result, planted_roots(), *q);
    }
}

using RegionKey = std::array<std::string, 5>;
std::set<RegionKey> keys(const std::vector<d::Root> &roots) {
    std::set<RegionKey> result;
    for (const auto &root : roots) {
        RegionKey key{std::to_string(root.count)};
        for (size_t i = 0; i < 4; ++i) {
            const auto t = root.endpoints[i].text();
            key[i + 1] = t.mantissa + "@" + t.exponent;
        }
        result.insert(std::move(key));
    }
    return result;
}

void counted_disk_continuation() {
    const auto known = planted_roots();
    const auto input = expanded_input(known);
    public_work_setting(input, CPS_METHOD_AUTO, WorkSetting::Unset);
    public_work_setting(input, CPS_METHOD_PIECEWISE, WorkSetting::Reset);
    public_work_setting(input, CPS_METHOD_AUTO, WorkSetting::Finite);
    public_work_setting(input, CPS_METHOD_PIECEWISE, WorkSetting::Finite);
    public_work_setting(input, CPS_METHOD_AUTO, WorkSetting::Iterations);
    const auto dense = d::dense(*input.get());
    auto config = d::maintained_piecewise_config();
    config.counted_parent_recenter = true;
    config.regime_exit = false; // Exercise the same persistent piecewise state across advances.
    cps_options q;
    q.goal = CPS_ROOT_APPROXIMATION;
    q.bits = 53;
    q.work_units = 1;
    {
        d::PiecewiseRootState limited(dense, config);
        const auto result = limited.advance(q);
        require(!result.goal_met && result.progress.work_units_this_call <= 1 &&
                !limited.statistics().recenter_levels, "the one-unit query entered a source rebuild");
    }
    q.work_units = 100000;
    {
        d::PiecewiseRootState uninterrupted(dense, config);
        check_goal(uninterrupted.advance(q), known, q);
        const auto &stats = uninterrupted.statistics();
        require(stats.recenter_checks == 1 && stats.recenter_located == 8 && stats.recenter_roots == 8,
                "the counted parent did not finish all eight roots from the expanded source");
    }
    d::PiecewiseRootState state(dense, config);
    q.cancel_data = &state;
    q.cancel = [](void *data) -> int {
        return static_cast<d::PiecewiseRootState *>(data)->statistics().recenter_levels > 0;
    };
    const auto stopped = state.advance(q);
    const auto old = keys(stopped.roots);
    require(stopped.termination == CPS_CANCELLED && state.statistics().recenter_levels == 1 &&
            state.statistics().recenter_roots == 0 && old.size() == 2040,
            "cancellation published a partial batch or lost an earlier rectangle");
    q.cancel = nullptr;
    q.cancel_data = nullptr;
    const auto resumed = state.advance(q);
    check_goal(resumed, known, q);
    const auto current = keys(resumed.roots);
    require(state.statistics().recenter_checks == 1 && std::includes(current.begin(), current.end(), old.begin(), old.end()),
            "continuation retried the bounded parent or displaced an old enclosure");
}

// A real polynomial on which a piecewise round ends with roots missing: a base of seeded signs of degree 2,041, times
// three conjugate pairs about 2^-27.5 apart and a real root. Auto's small-factor finisher proves the missing
// roots. Until 30 November 2026 it was never tried where the method uses the symmetry of real coefficients.
void real_small_factor() {
    const reference::Integer denominator = reference::Integer(1) << 28;
    const auto over = [&](int64_t numerator) { return reference::Rational(reference::Integer(numerator), denominator); };
    std::vector<reference::Complex> planted;
    for (int64_t k = 0; k < 3; ++k) {
        const auto real = over((int64_t(3) << 24) + k + 1), imag = over((int64_t(8) << 24) + k);
        planted.emplace_back(real, imag);
        planted.emplace_back(real, -imag);
    }
    planted.emplace_back(over((int64_t(3) << 24) + 5), 0);
    std::mt19937_64 random(2);
    reference::ComplexPolynomial base;
    for (size_t j = 0; j + planted.size() < 2049; ++j) base.emplace_back(random() & 1 ? 1 : -1, 0);
    const auto input = reference::input(reference::multiply(base, reference::from_roots(planted)));
    cps_options *raw_options = nullptr;
    require(cps_options_create(&raw_options) == CPS_OK, "failed to create public options");
    std::unique_ptr<cps_options, decltype(&cps_options_destroy)> q(raw_options, cps_options_destroy);
    require(cps_options_set_method(q.get(), CPS_METHOD_AUTO) == CPS_OK &&
            cps_options_set_goal(q.get(), CPS_ROOT_APPROXIMATION) == CPS_OK &&
            cps_options_set_precision(q.get(), 53) == CPS_OK, "failed to select the public counted goal");
    cps_result *raw_result = nullptr;
    require(cps_solve(input.get(), q.get(), &raw_result) == CPS_OK, "public solve failed");
    std::unique_ptr<cps_result, decltype(&cps_result_destroy)> result(raw_result, cps_result_destroy);
    const std::string diagnostics(cps_result_diagnostics(result.get()));
    const auto field = [&](const std::string &name) -> uint64_t {
        const auto at = diagnostics.find("; residual factor missing=");
        const auto value = at == std::string::npos ? at : diagnostics.find(name + "=", at);
        require(value != std::string::npos, "the small-factor finisher was not tried on real coefficients");
        return std::stoull(diagnostics.substr(value + name.size() + 1));
    };
    require(field("missing") && field("certified") == field("missing"), "the finisher left a missing root of the real polynomial");
    check_goal(*result, planted, *q);
    // Every region is exactly one of real and nonreal, and each planted root's region is labelled as the root is.
    for (const auto &root : result->roots) {
        require(root.realness != CPS_REAL_UNKNOWN, "a root of the real polynomial has no label");
        std::array<reference::Rational, 4> bounds;
        for (size_t i = 0; i < 4; ++i) {
            const auto t = root.endpoints[i].text();
            bounds[i] = reference::dyadic(t.mantissa, t.exponent);
        }
        for (const auto &z : planted)
            if (bounds[0] <= z.real && z.real <= bounds[1] && bounds[2] <= z.imag && z.imag <= bounds[3])
                require(root.realness == (z.imag == 0 ? CPS_REAL : CPS_NONREAL), "a planted root is labelled wrongly");
    }
}

void nested_count_bounds() {
    const std::vector<slong> fallback{-4, -8, -12};
    d::CountedRadiusSearch search(-12, -1, 4);
    std::set<slong> decided, retried;
    search.refine(-1, fallback, [&](slong exponent) -> std::optional<slong> {
        if (exponent != -1 && exponent != -8) return -1;
        decided.insert(exponent);
        return exponent == -1 ? 4 : 2;
    });
    require(search.sufficient() == -1 && !search.excluded(), "failed count changed the upper radius bound");
    search.refine(-1, fallback, [&](slong exponent) -> std::optional<slong> {
        require(!decided.contains(exponent) && retried.insert(exponent).second, "duplicate nested source count");
        return exponent < -5 ? 2 : 4;
    });
    require(search.sufficient() == -5, "higher-precision source counts lost the inner bracket");
    d::CountedRadiusSearch empty(-12, -1, 4);
    empty.refine(-1, fallback, [](slong) -> std::optional<slong> { return 0; });
    require(empty.excluded() && !empty.sufficient(), "an empty largest disk admitted an inner group");
}
} // namespace

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        nested_count_bounds();
        counted_disk_continuation();
        real_small_factor();
        std::cout << "Counted-parent radius bounds, complete recovery and finite continuation passed\n";
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
