#pragma once
#include "methods/piecewise/piecewise_residual.hpp"

namespace certpolysolve::detail {
// The Auto query supplies this capability to its direct piecewise state, or to each
// factor state of a split input whose factors it routed one by one. Its
// nearby secular children borrow the caller's cancellation token and deadline.
PiecewiseResidualResult finish_piecewise_residual(const DensePolynomial &p, std::vector<Root> &held,
    const RootIndex &index, const cps_options &options, uint64_t covered, uint64_t before);
} // namespace certpolysolve::detail
