#pragma once
// The chart controller supplies disjoint goal-sized owners from one original
// polynomial. The synchronous solver capability returns only a complete cover
// of the missing mass. A refusal may still have spent part of the parent call.
#include "core/cover.hpp"
#include "core/engine_statistics.hpp"

struct cps_options;

namespace certpolysolve::detail {
struct DensePolynomial;
class RootIndex;

struct PiecewiseResidualResult {
    std::vector<Root> additions;
    CandidateStatistics work{};
    uint64_t units = 0, metadata_visits = 0;
    uint64_t original_values = 0, owner_visits = 0;
    slong highest = 0;
    bool cancelled_after_count = false;
    // The accuracy goal: a counted cover of the missing roots was proved but a group would not split into single
    // roots. Offering again at the same number of missing copies would meet the same group.
    bool grouped = false;
};

using PiecewiseResidualFinisher = PiecewiseResidualResult (*)(const DensePolynomial &, std::vector<Root> &,
    const RootIndex &, const cps_options &, uint64_t covered, uint64_t before);

// The working precision the original-source quotient needs at least (make_piecewise_residual_source).
inline constexpr uint64_t piecewise_residual_minimum_bits = 64;
bool piecewise_residual_eligible(const cps_options &, uint64_t degree, uint64_t covered);

// The regions entering this guard already carry ORIGINAL complementary-factor
// counts. Check the public width, disjointness, ledger and total mass. In an
// individual continuation require every count-one proof before enriching facts.
bool piecewise_residual_cover_meets_goal(std::vector<Root> &regions, const std::vector<Root> &held,
    const RootIndex &index, const cps_options &, uint64_t missing, slong bits);
} // namespace certpolysolve::detail
