#pragma once
// Models of the input at many points at one precision (PiecewiseJetSource), for the cluster study
// (piecewise_clusters.cpp). input_jet_model makes a model's Taylor coefficients by Horner's rule with K + 1
// accumulators, an acb multiplication and addition a term and accumulator. Here the polynomials p^(k) / k!,
// k = 0 .. K, are kept as coefficient vectors (coefficient j of the k-th is C(j + k, k) a_(j+k)), each with the
// block evaluator that the source finisher uses for the value and the derivative (dot products over blocks of
// about sqrt(n) terms, disk errors between blocks), so that a model costs K + 1 block evaluations: about a sixth
// of the time a term at these precisions. The polynomials are made as they are first asked for and kept.
//
// What is proved is what the two parts prove: each coefficient ball of the k-th polynomial holds
// C(j + k, k) a_(j+k) (a ball times an exact integer, rounded outward); the block evaluator returns a ball that
// holds the polynomial's value at the point; and jet_model_from_taylor makes the model from those balls with
// Taylor's remainder (jet_model.hpp). Checked against exact arithmetic beside input_jet_model
// (tests/test_jet_model.cpp).
//
// Calls are exclusive (the evaluators own scratch); no view of the source is retained by a model.
#include "numeric/evaluate/disk_blocked_polynomial_evaluator.hpp"
#include "numeric/models/jet_model.hpp"
#include "core/resource_limits.hpp"
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

namespace certpolysolve::detail {
class PiecewiseJetSource final {
    ComplexPolynomial coefficients_;
    const slong precision_;
    std::vector<std::unique_ptr<DiskBlockedPolynomialEvaluator>> derivatives_; // [k] evaluates p^(k) / k!

    std::unique_ptr<DiskBlockedPolynomialEvaluator> evaluator(slong k) const {
        const slong length = acb_poly_length(coefficients_.value());
        ComplexPolynomial divided;
        acb_poly_fit_length(divided.value(), length - k);
        // C(j + k, k), from C(k, k) = 1 by C(j + 1 + k, k) = C(j + k, k) (j + 1 + k) / (j + 1), exactly.
        Integer binomial;
        fmpz_one(binomial.value());
        ComplexBall scaled;
        for (slong j = 0; j + k < length; ++j) {
            acb_mul_fmpz(scaled.value(), coefficients_.value()->coeffs + (j + k), binomial.value(), precision_);
            acb_poly_set_coeff_acb(divided.value(), j, scaled.value());
            fmpz_mul_si(binomial.value(), binomial.value(), j + 1 + k);
            fmpz_divexact_si(binomial.value(), binomial.value(), j + 1);
        }
        return std::make_unique<DiskBlockedPolynomialEvaluator>(std::move(divided), precision_);
    }

  public:
    // `coefficients`: the polynomial's enclosure at `precision` (index 0 the constant term), of positive degree.
    PiecewiseJetSource(ComplexPolynomial coefficients, slong precision)
        : coefficients_(std::move(coefficients)), precision_(precision) {
        if (acb_poly_degree(coefficients_.value()) < 1 || precision < 2)
            throw std::invalid_argument("a jet source needs a polynomial of positive degree and a precision");
    }
    PiecewiseJetSource(const PiecewiseJetSource &) = delete;
    PiecewiseJetSource &operator=(const PiecewiseJetSource &) = delete;
    slong precision() const { return precision_; }
    slong degree() const { return acb_poly_degree(coefficients_.value()); }
    // Original array plus each prepared divided polynomial, its evaluator derivative,
    // powers and block sums. Four lengths cover those two arrays and both short tables.
    // Six mantissas include real/imaginary midpoint allocation and rounding scratch.
    static uint64_t storage_bound(uint64_t length, uint64_t columns, slong bits) {
        const auto bytes = resources::add(sizeof(acb_struct), resources::multiply(6, uint64_t(bits) / 8 + 1));
        return resources::multiply(resources::multiply(length, resources::add(1, resources::multiply(4, columns))), bytes);
    }
    uint64_t retained_storage_bound() const {
        return storage_bound(static_cast<uint64_t>(degree() + 1), derivatives_.size(), precision_);
    }
    // The polynomials up to p^(order) / order! that have not been made yet; the number made by this call.
    slong prepare(slong order) {
        if (order < 0 || order > degree()) throw std::invalid_argument("a jet's order is from zero to the degree");
        slong made = 0;
        while (static_cast<slong>(derivatives_.size()) <= order) {
            derivatives_.push_back(evaluator(static_cast<slong>(derivatives_.size())));
            ++made;
        }
        return made;
    }
    // The model of the source on the disc |z - center| <= 2^radius_log2, of the given order (from one to the
    // degree), as input_jet_model's: the same statement, the Taylor coefficients by the block evaluator. Nothing
    // where an evaluation is not finite. Throws as jet_model_from_taylor does (an inexact centre).
    std::optional<RootModel> model(const acb_t center, slong radius_log2, slong order) {
        if (order < 1) throw std::invalid_argument("a jet model's order is at least one");
        prepare(order);
        std::vector<ComplexBall> taylor(static_cast<size_t>(order + 1));
        for (slong k = 0; k <= order; ++k)
            if (!derivatives_[static_cast<size_t>(k)]->evaluate_value(taylor[static_cast<size_t>(k)].value(), center))
                return std::nullopt;
        return jet_model_from_taylor(coefficients_.coefficients(), center, radius_log2, std::move(taylor));
    }

    // One center will use these coefficients. Release each divided derivative before making the next.
    // The caller charges each column before construction and checks the final remainder pass separately.
    template<class Permit>
    std::optional<RootModel> model_once(const acb_t center, slong radius_log2, slong order, Permit permit) const {
        if (order < 1 || order > degree()) throw std::invalid_argument("invalid single-center jet order");
        std::vector<ComplexBall> taylor(static_cast<size_t>(order + 1));
        for (slong k = 0; k <= order; ++k) {
            if (!permit(k)) return {};
            if (!evaluator(k)->evaluate_value(taylor[static_cast<size_t>(k)].value(), center)) return {};
        }
        if (!permit(order + 1)) return {};
        return jet_model_from_taylor(coefficients_.coefficients(), center, radius_log2, std::move(taylor));
    }
};
} // namespace certpolysolve::detail
