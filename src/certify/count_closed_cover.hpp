#pragma once
#include "core/cover.hpp"
#include "core/query.hpp"
#include <optional>
#include <span>

namespace certpolysolve::detail {
// Evidence for at least region.count roots of ONE original source. Other
// factors or a widened power image may contribute additional roots. This is
// deliberately a different type from a publishable exact-count Root.
// Multiplicity/realness describe the indicated root subset until closure.
struct RootCountLowerBound {
    Root region;
};

struct CountClosureWork {
    uint64_t endpoint_comparisons = 0, containment_tests = 0;
    uint64_t closed_components = 0, reused_regions = 0, unclosed_components = 0;
    bool cancelled = false;
};

// A conservative linear guard for replacing an entire source cover. If any
// current root region already meets the requested goal, only a complete
// candidate whose every region meets it can replace that cover wholesale.
// Mixed covers can still help through contained count closure below. This
// avoids a pairwise attribution search and never loses an attained root goal.
bool preserves_goal_regions(const std::vector<Root> &candidate, bool candidate_complete,
                            const std::vector<Root> &current, const cps_options &options, slong precision);

// `base` has disjoint finite published rectangles with exact original-source
// counts. Lower bounds can overlap, be incomplete, or lie outside base.
// Replace a base component R only when disjoint contained lower bounds sum
// to its exact count. Then every lower bound is an exact count; no residual
// root remains in R. An unclosed component is kept WHOLE, never published
// beside overlapping fine proofs with a fictitious residual count.
//
// Association sweeps stored endpoints, O((n+m) log(n+m)) comparisons without
// expanding compact exponents. Exact actual-box disjointness checks guard
// publication too. The caller admits storage for the arrays/copies first.
// Returns no replacement on cancellation, invalid base, or no closed group.
// Inputs are unchanged even if cancellation interrupts a comparison.
std::optional<std::vector<Root>> close_counted_components(const std::vector<Root> &base,
                                                          std::span<const RootCountLowerBound> lower, slong precision,
                                                          const cps_options &options, CountClosureWork &work);
} // namespace certpolysolve::detail
