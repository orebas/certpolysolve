#include "certify/source_jet_count.hpp"
#include "core/dovetail.hpp"
#include "core/telemetry.hpp"

namespace certpolysolve::detail {
namespace {
// At any boundary point the original value is g(z)+h(z), |h(z)|≤E.
// Enclosing the constant shifts t h(z), 0≤t≤1, excludes a zero throughout
// this homotopy. The shift need not be constant as the boundary point moves.
DiskCount count_with_remainder(ComplexPolynomial &polynomial, const RealBall &error, const arf_t radius,
                               slong precision, CountContext *context) {
    const slong degree = acb_poly_degree(polynomial.value());
    if (degree < 1 || !arb_is_nonnegative(error.value()) || !arb_is_finite(error.value())) return {};
    acb_add_error_arb(polynomial.value()->coeffs, error.value());
    ComplexBall origin;
    return pellet_count(polynomial.value(), origin.value(), radius, precision,
                        subdivision_graeffe_steps(degree), -1, context);
}
} // namespace

DiskCount count_source_jet(const RootModel &model, const RealBall &fraction, slong precision, CountContext *context) {
    if (!model.input_jet || model.divisor_index() || precision < 2 ||
        !arb_is_exact(fraction.value()) || !arb_is_positive(fraction.value()) ||
        arf_cmp_ui(arb_midref(fraction.value()), 1) > 0 || !acb_is_finite(model.center.value()) ||
        !arb_is_finite(model.radius.value()) || !arb_is_positive(model.radius.value()))
        return {};
    auto target = restricted_root_model(model, fraction, precision);
    Float unit;
    arf_one(unit.value());
    return count_with_remainder(target.polynomial, target.error, unit.value(), precision, context);
}

std::optional<TranslatedSourceJet> TranslatedSourceJet::make(const RootModel &parent, const ComplexBall &center,
                                                            slong precision, CountContext &context) {
    if (precision < 2 || !parent.input_jet || parent.divisor_index() || parent.taylor_error_order < 1 ||
        acb_poly_degree(parent.polynomial.value()) < 1 || !arb_is_zero(parent.omitted_band_error.value()) ||
        !arb_equal(parent.taylor_model_error.value(), parent.error.value()) ||
        !arb_is_nonnegative(parent.error.value()) || !arb_is_finite(parent.error.value()) ||
        !arb_is_positive(parent.radius.value()) || !arb_is_exact(parent.radius.value()) ||
        !arb_is_finite(parent.radius.value()) || !acb_is_finite(parent.center.value()) ||
        !acb_is_finite(center.value()) || !acb_is_exact(center.value())) return {};
    TranslatedSourceJet result;
    ComplexBall offset;
    acb_sub(offset.value(), center.value(), parent.center.value(), precision);
    acb_div_arb(offset.value(), offset.value(), parent.radius.value(), precision);
    acb_abs(result.offset_.value(), offset.value(), precision);
    RealBall one;
    arb_one(one.value());
    if (!arb_lt(result.offset_.value(), one.value())) return {};
    const double work = block_taylor_shift_operations(parent.polynomial.value(), precision);
    if (!context.covers(work)) {
        context.pending = work;
        return {};
    }
    {
        StageTimer timer(context.statistics.taylor_shift_ns);
        acb_poly_taylor_shift(result.polynomial_.value(), parent.polynomial.value(), offset.value(), precision);
    }
    ++context.statistics.taylor_shifts;
    context.metered += work;
    result.parent_radius_ = parent.radius;
    result.tail_ = parent.taylor_model_error;
    result.order_ = parent.taylor_error_order;
    result.precision_ = precision;
    return result;
}

DiskCount TranslatedSourceJet::count(const RealBall &physical_radius, CountContext &context) const {
    if (!arb_is_positive(physical_radius.value()) || !arb_is_finite(physical_radius.value()) ||
        !arb_is_exact(physical_radius.value())) return {};
    RealBall radius, reach, error, one;
    arb_one(one.value());
    arb_div(radius.value(), physical_radius.value(), parent_radius_.value(), precision_);
    arb_add(reach.value(), offset_.value(), radius.value(), precision_);
    if (!arb_is_exact(radius.value()) || !arb_lt(reach.value(), one.value())) return {};
    // In parent coordinates the tail is bounded by E |w|^order, and
    // |w|≤offset+radius on this entire physical disk.
    arb_pow_ui(error.value(), reach.value(), static_cast<ulong>(order_), precision_);
    arb_mul(error.value(), error.value(), tail_.value(), precision_);
    auto perturbed = polynomial_;
    return count_with_remainder(perturbed, error, arb_midref(radius.value()), precision_, &context);
}
} // namespace certpolysolve::detail
