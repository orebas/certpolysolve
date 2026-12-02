#pragma once
#include "certify/counting.hpp"
#include "numeric/models/root_model.hpp"

namespace certpolysolve::detail {
// Counts roots of the original source in |z − center| < model.radius * fraction.
// Only a whole-input Taylor jet with no removed monomial can use this certificate.
// An inconclusive disk leaves every possible count open.
DiskCount count_source_jet(const RootModel &model, const RealBall &fraction, slong precision,
                           CountContext *context = nullptr);

// An owned translation of a whole-input Taylor jet. Every new radius refers to
// the same physical center, so the polynomial shift is paid only once. The
// zero of the analytic remainder stays at the original center.
class TranslatedSourceJet {
    ComplexPolynomial polynomial_;
    RealBall parent_radius_, offset_, tail_;
    slong order_ = 0, precision_ = 0;
    TranslatedSourceJet() = default;

  public:
    static std::optional<TranslatedSourceJet> make(const RootModel &, const ComplexBall &physical_center,
                                                   slong precision, CountContext &);
    DiskCount count(const RealBall &physical_radius, CountContext &) const;
};
} // namespace certpolysolve::detail
