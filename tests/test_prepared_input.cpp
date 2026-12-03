// A method handed an input with its exact preparation (PreparedInput) returns what it returns when it prepares for
// itself: the same regions bit for bit, the same counts, work and diagnostics. The secular and classical recipes take
// the preparation's products in place of their own identical calls (SolveState::Impl::preprocess); piecewise takes
// the preparation whole. Checked on a real square-free input, a real one with repeated factors, Gaussian ones, a
// polynomial in x^3 behind zero roots, an input whose import a small exact allowance refuses, a real-only query, and
// a factor of a decomposition as an input of its own.
#include "solve/policies.hpp"
#include "solve/solve_state.hpp"
#include "solve/prepared_piecewise.hpp"
#include "numeric/exact/exact_preprocessing.hpp"
#include "numeric/arithmetic/polynomial_arithmetic.hpp"
#include <certpolysolve/certpolysolve.hpp>
#include "exact_winding_api.hpp"
#include "internal.hpp"
#include <iostream>
#include <string>

namespace d = certpolysolve::detail;
using namespace reference;

namespace {
// The first field that differs between two answers, or nothing.
std::string difference(const cps_result &a, const cps_result &b) {
    if (a.degree != b.degree) return "degree";
    if (a.complete != b.complete || a.goal_met != b.goal_met) return "complete or goal_met";
    if (a.termination != b.termination) return "termination";
    if (a.work_bits != b.work_bits) return "work_bits";
    if (a.squarefree != b.squarefree) return "the square-free verdict";
    if (a.progress.work_units_this_call != b.progress.work_units_this_call) return "work units";
    if (a.progress.stop_reason != b.progress.stop_reason) return "the stop reason";
    if (a.progress.preprocessing_limited != b.progress.preprocessing_limited) return "preprocessing_limited";
    if (a.statistics.exact_factors != b.statistics.exact_factors) return "exact_factors";
    if (a.statistics_v2.work_units != b.statistics_v2.work_units) return "statistics_v2.work_units";
    if (a.diagnostics != b.diagnostics) return "diagnostics: \"" + a.diagnostics + "\" and \"" + b.diagnostics + "\"";
    if (a.roots.size() != b.roots.size()) return "the number of regions";
    for (size_t i = 0; i < a.roots.size(); ++i) {
        const auto &x = a.roots[i], &y = b.roots[i];
        if (!acb_equal(x.box.value(), y.box.value())) return "region " + std::to_string(i);
        if (x.count != y.count || x.multiplicity != y.multiplicity || x.realness != y.realness)
            return "the count, multiplicity or realness of region " + std::to_string(i);
        if (x.certificate != y.certificate) return "the certificate of region " + std::to_string(i);
    }
    return {};
}

void same(const cps_result &own, const cps_result &handed, const std::string &what) {
    const auto differs = difference(own, handed);
    if (!differs.empty()) {
        std::cerr << what << ": a method handed its preparation differs in " << differs << '\n';
        std::exit(1);
    }
}

Polynomial rising(size_t degree) {
    Polynomial p(degree + 1);
    for (size_t j = 0; j < p.size(); ++j) p[j] = Rational(static_cast<long long>(j) + 1);
    return p;
}

cps_options approximation() {
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    return options;
}

// Both engines on one input, each preparing for itself and each handed the preparation.
void compare(const certpolysolve::Polynomial &input, const cps_options &options, const std::string &name,
             bool piecewise = true) {
    const auto dense = d::dense(*input.get());
    for (const auto method : {CPS_METHOD_SECULAR, CPS_METHOD_CLASSICAL}) {
        for (const bool complete : {false, true}) {
            if (complete && (method == CPS_METHOD_CLASSICAL || options.real_only)) continue;
            const auto policy = complete ? d::complete_global_policy(method) : d::maintained_method_policy(method);
            d::SolveState own(dense, policy);
            const auto expected = own.advance(&options);
            // The power composition as piecewise's config asks for it and as it does not: the engine takes the
            // products only where they were made in its own power of x, and gives the same answer either way.
            for (const bool power_composition : {true, false}) {
                d::SolveState handed(d::PreparedInput::make(dense, options, power_composition), policy);
                same(expected, handed.advance(&options),
                     name + (method == CPS_METHOD_SECULAR ? ", secular" : ", classical") + (complete ? " (complete)" : "") +
                         (power_composition ? "" : ", prepared without the power composition"));
            }
        }
    }
    if (!piecewise) return;
    const auto config = d::maintained_piecewise_config();
    d::PreparedPiecewiseState own(dense, config);
    const auto expected = own.advance(options);
    d::PreparedPiecewiseState handed(d::PreparedInput::make(dense, options, config.power_composition), config);
    same(expected, handed.advance(options), name + ", piecewise");
    // A preparation made the other way is not taken, and the state prepares for itself.
    d::PreparedPiecewiseState other(d::PreparedInput::make(dense, options, !config.power_composition), config);
    same(expected, other.advance(options), name + ", piecewise, prepared without the power composition");
}
} // namespace

int main() {
    try {
        const auto options = approximation();
        const Polynomial linear{Rational(-3, 2), Rational(1)};
        const Polynomial quadratic{Rational(3), Rational(1), Rational(1)};
        const auto repeated = multiply(multiply(multiply(rising(40), linear), linear),
                                       multiply(multiply(quadratic, quadratic), quadratic));

        // What the preparation keeps of its steps.
        {
            const auto plain = d::PreparedInput::make(d::dense(*reference::input(rising(60)).get()), options, true);
            const auto &kept = plain.preparation().products;
            require(plain.preparation().nonzero_squarefree && kept.proof == d::ModularSquarefreeResult::Proved &&
                        !kept.imported && !kept.integer_factors && !kept.gaussian,
                    "a square-free input's preparation does not keep its proof alone");
            const auto split = d::PreparedInput::make(d::dense(*reference::input(repeated).get()), options, true);
            const auto &products = split.preparation().products;
            require(!split.preparation().nonzero_squarefree && products.proof &&
                        products.proof != d::ModularSquarefreeResult::Proved && products.imported == true &&
                        products.integer_factors &&
                        products.integer_factors->size() == split.preparation().factors.size() &&
                        split.preparation().factors.size() == 3,
                    "a repeated input's preparation does not keep its import and its three factors");
        }

        compare(reference::input(rising(60)), options, "real, square-free");
        compare(reference::input(repeated), options, "real, repeated factors");
        {
            auto accuracy = cps_options{};
            compare(reference::input(repeated), accuracy, "real, repeated factors, the default goal");
        }

        // Gaussian coefficients: square-free, and times the square of z - (1 + 2i).
        ComplexPolynomial gaussian(31);
        for (size_t j = 0; j < gaussian.size(); ++j)
            gaussian[j] = Complex{Rational(static_cast<long long>(j) + 1), Rational(static_cast<long long>(j % 3) - 1)};
        const ComplexPolynomial root{Complex{Rational(-1), Rational(-2)}, Complex{Rational(1), Rational(0)}};
        compare(reference::input(gaussian), options, "Gaussian, square-free");
        compare(reference::input(multiply(multiply(gaussian, root), root)), options, "Gaussian, a double root");

        // x^5 q(x^3) with q = rising(20) (x - 2)^2: zero roots, and a polynomial in a power of x.
        {
            const Polynomial two{Rational(-2), Rational(1)};
            const auto q = multiply(multiply(rising(20), two), two);
            Polynomial composite(5 + 3 * (q.size() - 1) + 1);
            for (size_t j = 0; j < q.size(); ++j) composite[5 + 3 * j] = q[j];
            compare(reference::input(composite), options, "zero roots and a polynomial in x^3");
        }
        // x^4 (x^2 + 3): the secular recipe prepares the nonzero part as a polynomial in x^2, piecewise as it is.
        {
            const Polynomial behind_zeros{Rational(0), Rational(0), Rational(0), Rational(0), Rational(3), Rational(0), Rational(1)};
            compare(reference::input(behind_zeros), options, "zero roots and x^2 + 3");
        }

        // A small exact allowance refuses the integer import (coefficients of 200 bits and more).
        {
            Polynomial large(25);
            for (size_t j = 0; j < large.size(); ++j) {
                Rational c(static_cast<long long>(2 * j) + 1);
                for (int k = 0; k < 4; ++k) c = c * Rational(1LL << 50);
                large[j] = c + Rational(static_cast<long long>(j));
            }
            auto tight = options;
            tight.exact_budget = 64;
            compare(reference::input(multiply(multiply(large, linear), linear)), tight, "an import refused by the exact allowance");
        }

        // A real-only query: the engine counts x among its factors, and takes no product made for the complex query.
        {
            auto real_only = options;
            real_only.real_only = true;
            const Polynomial x{Rational(0), Rational(1)};
            compare(reference::input(multiply(multiply(repeated, x), x)), real_only, "a real-only query", false);
        }

        // A factor of the decomposition as an input of its own, proved square-free by the decomposition.
        {
            const auto dense = d::dense(*reference::input(repeated).get());
            const auto whole = d::PreparedInput::make(dense, options, true);
            size_t solved = 0;
            for (size_t i = 0; i < whole.preparation().factors.size(); ++i) {
                const auto &factor = whole.preparation().factors[i];
                if (factor.polynomial.coefficients.size() <= 3) continue;
                for (const bool complete : {false, true}) {
                    const auto policy = complete ? d::complete_global_policy(CPS_METHOD_SECULAR)
                                                 : d::maintained_method_policy(CPS_METHOD_SECULAR);
                    d::SolveState own(factor.polynomial, policy);
                    d::SolveState handed(d::PreparedInput::factor(whole, i), policy);
                    same(own.advance(&options), handed.advance(&options), "a factor as an input of its own");
                }
                ++solved;
            }
            require(solved == 1, "the repeated fixture does not have one factor of degree 3 or more");
        }
        std::cout << "a method handed its preparation answers as one that prepares for itself\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
