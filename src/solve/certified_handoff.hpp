#pragma once
#include "core/cover.hpp"
#include "core/query.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include <vector>

namespace certpolysolve::detail {
class PreparedPiecewiseState;
class SolveState;

// Original-source proofs in a prepared leaf's variable y, before x^power=y
// and multiplication by the exact factor's multiplicity. The private producer
// establishes their relationship to the input; no numerical state is imported.
struct FactorCertificates {
    uint64_t multiplicity = 1;
    ulong power = 1;
    uint64_t precision = 64;
    std::vector<Root> retained;
};

struct CertificateHandoffStatistics {
    struct Publication {
        uint64_t sources = 0, refused_sources = 0, mapped_regions = 0, power_images = 0;
        uint64_t closed_components = 0, reused_regions = 0, unclosed_components = 0;
        uint64_t endpoint_comparisons = 0, containment_tests = 0, temporary_estimate = 0;
        bool storage_refused = false, cancelled = false, previous_retained = false, previous_goal_refused = false;
    } publication;
};

// Move-only proof authority minted by the producer, consumed with that SAME
// original input by the recipient. It contains no local models, exact factor
// coefficient copies, candidate points, EA state, or separate solve budget.
class CertifiedHandoff {
    friend class PreparedPiecewiseState;
    friend class SolveState;
    DensePolynomial input_;
    std::vector<FactorCertificates> factors_;
    cps_result previous_;
    CertifiedHandoff() = default;
  public:
    CertifiedHandoff(CertifiedHandoff &&) = default;
    CertifiedHandoff &operator=(CertifiedHandoff &&) = default;
    CertifiedHandoff(const CertifiedHandoff &) = delete;
    CertifiedHandoff &operator=(const CertifiedHandoff &) = delete;
};
} // namespace certpolysolve::detail
