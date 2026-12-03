#include "methods/piecewise/piecewise_residual.hpp"
#include "methods/piecewise/root_index.hpp"
#include "core/query.hpp"
#include <algorithm>
#include <bit>

namespace certpolysolve::detail {
bool piecewise_residual_eligible(const cps_options &o, uint64_t degree, uint64_t covered) {
    // Auto on the whole plane, under a goal a published region meets by its width and count: counted
    // approximation, the cluster radius, and the accuracy goal (the finisher then publishes only single simple
    // roots), at any requested precision and tolerance, whatever the caller's resource limits (each is charged
    // as the ordinary route charges it), an iteration budget included: the finisher is the piecewise method's own
    // work, which the budget does not bound (it bounds each solve of the classical and secular methods; until 2
    // December 2026 a call with a budget did not get the finisher). Not here: a forced method keeps its own path; a
    // region or real-only query asks about part of the roots; staged and program-lift queries are internal steps of
    // other routes. The source needs 64 working bits. Until 29 November 2026 it ran only on counted approximation at
    // exactly 53 bits, with every resource limit at its default and a 768-bit cap.
    const bool goal = o.goal == CPS_ROOT_APPROXIMATION || o.goal == CPS_ROOT_ACCURACY || o.goal == CPS_CLUSTER_RADIUS;
    if (!covered || covered >= degree || o.method != CPS_METHOD_AUTO || o.region.set() || o.real_only || !goal ||
        o.max_work_bits < piecewise_residual_minimum_bits || o.staged_goal || o.program_lift_factor)
        return false;
    // Each new pole queries the original polynomial and all held root boxes.
    // Limit the complementary degree to two missing poles per bit of N,
    // and at the 64-pole ceiling used by the qualified small-factor solver.
    return degree - covered <= std::min<uint64_t>(64, 2 * static_cast<uint64_t>(std::bit_width(degree)));
}

bool piecewise_residual_cover_meets_goal(std::vector<Root> &regions, const std::vector<Root> &held,
                                        const RootIndex &index, const cps_options &o, uint64_t missing, slong bits) {
    uint64_t accounted = 0;
    for (auto &root : regions) {
        if (!root.count || root.count > missing - accounted ||
            (o.goal == CPS_ROOT_ACCURACY && (root.count != 1 || root.multiplicity != 1)) ||
            !meets_goal(root, o, bits) || index.overlaps(root, held))
            return false;
        accounted += root.count;
        if (root.count == 1) root.multiplicity = 1;
        if (root.realness == CPS_REAL_UNKNOWN && !arb_contains_zero(acb_imagref(root.box.value())))
            root.realness = CPS_NONREAL;
    }
    return accounted == missing && disjoint(regions, bits);
}
} // namespace certpolysolve::detail
