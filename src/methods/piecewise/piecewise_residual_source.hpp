#pragma once

#include "numeric/evaluate/monic_source.hpp"
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

struct cps_options;

namespace certpolysolve::detail {
struct DensePolynomial;
struct Root;

// Cumulative physical work since the caller's chosen checkpoint. The locator
// counts each occurrence in the held power sums and sample denominators. The
// source counts one visit per distinct held box, also on a rejected point.
struct PiecewiseResidualSourceWork {
    uint64_t source_values = 0, owner_visits = 0, small_sweeps = 0;
};

bool piecewise_residual_owners_meet_goal(std::span<const Root> held, uint64_t expected_mass,
    slong bits, const cps_options &options);

// Corrected Newton-sum proposals. A successful result consists of exact dyadic
// points in the original coordinate. The caller certifies them on the source.
std::vector<ComplexBall> piecewise_residual_starts(const DensePolynomial &p, std::span<const Root> held,
    uint64_t missing, slong bits, const cps_options &options, PiecewiseResidualSourceWork &work);

// The monic missing factor P / (leading(P) * held_factors). All boxes must
// belong to one already certified disjoint ledger. A possibly multiple box
// contributes its exact count of roots. The result owns its coefficient and
// owner snapshots and scratch; options and work must outlive its sequential use.
std::unique_ptr<MonicSource> make_piecewise_residual_source(const DensePolynomial &p, std::span<const Root> held,
    uint64_t missing, slong bits, const cps_options &options, PiecewiseResidualSourceWork &work);

namespace piecewise_residual_detail {
// Shared by the node locator and the certified evaluator. The caller owns
// the scratch row, which the balanced product overwrites.
ComplexBall product(std::span<ComplexBall> factors, slong bits);
}
} // namespace certpolysolve::detail
