#include "methods/piecewise/piecewise_residual_source.hpp"
#include "core/cover.hpp"
#include "core/query.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include "numeric/evaluate/disk_blocked_polynomial_evaluator.hpp"
#include <stdexcept>

namespace certpolysolve::detail {
namespace piecewise_residual_detail {
ComplexBall product(std::span<ComplexBall> factors, slong bits) {
    if (factors.empty()) {
        ComplexBall one;
        acb_one(one.value());
        return one;
    }
    for (size_t n = factors.size(); n > 1; n = (n + 1) / 2) {
        for (size_t j = 0; j < n / 2; ++j)
            acb_mul(factors[j].value(), factors[2*j].value(), factors[2*j+1].value(), bits);
        if (n % 2)
            acb_set(factors[n/2].value(), factors[n-1].value());
    }
    return factors.front();
}
} // namespace piecewise_residual_detail

bool piecewise_residual_owners_meet_goal(std::span<const Root> held, uint64_t expected_mass,
                                         slong bits, const cps_options &options) {
    for (const auto &root : held) {
        if (!root.count || root.count > expected_mass || !meets_goal(root, options, bits))
            return false;
        expected_mass -= root.count;
    }
    return expected_mass == 0;
}

namespace {
ComplexPolynomial snapshot(const DensePolynomial &p, slong bits) {
    ComplexPolynomial result;
    ComplexBall coefficient;
    for (size_t i = 0; i < p.coefficients.size(); ++i) {
        p.coefficients[i].enclose(coefficient.value(), bits);
        acb_poly_set_coeff_acb(result.value(), static_cast<slong>(i), coefficient.value());
    }
    return result;
}

class ResidualSource final : public MonicSource {
    struct Owner {
        ComplexBall center, box;
        Magnitude radius;
        ulong count;
    };
    slong degree_, bits_;
    uint64_t terms_;
    ComplexBall leading_;
    DiskBlockedPolynomialEvaluator original_;
    std::vector<Owner> owners_;
    std::vector<ComplexBall> factors_;
    const cps_options &options_;
    PiecewiseResidualSourceWork &work_;

    bool enclose(acb_t value, acb_ptr derivative, acb_srcptr z, slong bits) {
        if (bits != bits_ || !acb_is_finite(z) || options_.cancelled())
            return false;
        Magnitude gamma, distance, gap, ratio;
        ComplexBall log_derivative, term;
        for (size_t i = 0; i < owners_.size(); ++i) {
            if (i % 256 == 0 && options_.cancelled())
                return false;
            const auto &owner = owners_[i];
            ++work_.owner_visits;
            auto factor = factors_[i].value();
            acb_sub(factor, z, owner.center.value(), bits);
            acb_get_mag_lower(distance.value(), factor);
            mag_sub_lower(gap.value(), distance.value(), owner.radius.value());
            if (mag_is_zero(gap.value()))
                return false;
            mag_div(ratio.value(), owner.radius.value(), gap.value());
            mag_mul_ui(ratio.value(), ratio.value(), owner.count);
            mag_add(gamma.value(), gamma.value(), ratio.value());
            if (owner.count > 1)
                acb_pow_ui(factor, factor, owner.count, bits);
            if (derivative) {
                acb_sub(term.value(), z, owner.box.value(), bits);
                if (acb_contains_zero(term.value()))
                    return false;
                acb_inv(term.value(), term.value(), bits);
                acb_addmul_ui(log_derivative.value(), term.value(), owner.count, bits);
            }
        }
        auto denominator = piecewise_residual_detail::product(factors_, bits);
        acb_mul(denominator.value(), denominator.value(), leading_.value(), bits);
        if (acb_contains_zero(denominator.value()))
            return false;

        // On the whole query, |log((z-h)/(z-alpha))| <= delta/(|z-h|-delta)
        // for each root alpha in the owner disk of center h and radius delta.
        // Thus the midpoint denominator divided by the true one lies in the
        // disk centered at 1 with radius exp(gamma)-1, also for grouped owners.
        Magnitude relative;
        mag_expm1(relative.value(), gamma.value());
        if (!mag_is_finite(relative.value()))
            return false;
        ++work_.source_values;
        ComplexBall raw, raw_derivative;
        if (derivative ? !original_.evaluate(raw.value(), raw_derivative.value(), z)
                       : !original_.evaluate_value(raw.value(), z))
            return false;
        const auto quotient = [&](acb_ptr out, acb_srcptr numerator) {
            Magnitude error;
            acb_div(out, numerator, denominator.value(), bits);
            acb_get_mag(error.value(), out);
            mag_mul(error.value(), error.value(), relative.value());
            acb_add_error_mag(out, error.value());
        };
        quotient(value, raw.value());
        if (derivative) {
            quotient(derivative, raw_derivative.value());
            acb_submul(derivative, value, log_derivative.value(), bits);
        }
        return acb_is_finite(value) && (!derivative || acb_is_finite(derivative));
    }

  public:
    ResidualSource(const DensePolynomial &p, std::span<const Root> held, uint64_t missing, slong bits,
                   const cps_options &options, PiecewiseResidualSourceWork &work)
        : degree_(static_cast<slong>(missing)), bits_(bits), terms_(p.coefficients.size()),
          original_(snapshot(p, bits), bits), factors_(held.size()), options_(options), work_(work) {
        p.coefficients.back().enclose(leading_.value(), bits);
        auto remaining = terms_ - 1 - missing;
        owners_.reserve(held.size());
        for (const auto &root : held) {
            if (!root.count || root.count > remaining)
                throw std::invalid_argument("inconsistent held-root counts");
            remaining -= root.count;
            auto &owner = owners_.emplace_back();
            owner.count = static_cast<ulong>(root.count);
            owner.box = root.box;
            acb_get_mid(owner.center.value(), root.box.value());
            mag_hypot(owner.radius.value(), arb_radref(acb_realref(root.box.value())),
                      arb_radref(acb_imagref(root.box.value())));
        }
        if (remaining)
            throw std::invalid_argument("held roots and residual degree disagree");
    }

    slong degree() const override { return degree_; }
    bool real() const override { return false; }
    uint64_t terms() const override { return terms_; }
    SourceMetadata metadata() const override {
        return {degree_, false, true, SourceRepresentation::SecularNumerator, InputSemantics::Unknown, false};
    }
    bool evaluate(acb_t value, acb_t derivative, const acb_t z, slong bits) override {
        return enclose(value, derivative, z, bits);
    }
    bool evaluate_value(acb_t value, const acb_t z, slong bits) override {
        return enclose(value, nullptr, z, bits);
    }
};
} // namespace

std::unique_ptr<MonicSource> make_piecewise_residual_source(const DensePolynomial &p, std::span<const Root> held,
    uint64_t missing, slong bits, const cps_options &options, PiecewiseResidualSourceWork &work) {
    if (bits < 64 || !missing || p.coefficients.empty() || missing >= p.coefficients.size()-1)
        return {};
    return std::make_unique<ResidualSource>(p, held, missing, bits, options, work);
}
} // namespace certpolysolve::detail
