#pragma once
#include "methods/piecewise/piecewise_config.hpp"
#include "methods/piecewise/piecewise_statistics.hpp"
#include "core/cover.hpp"
#include "solve/certified_handoff.hpp"
#include "core/query.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include "numeric/exact/prepared_structure.hpp"
#include "numeric/exact/exact_preprocessing.hpp"
#include "solve/auto_selection.hpp"
#include "solve/real_line_routing.hpp"
#include <memory>
#include <optional>
#include <vector>

namespace certpolysolve::detail {
// How Auto's dispatch has one factor of a split input solved: as it would solve the factor were it the input
// (complex_query.cpp, factor_choices). A factor of degree 1 or 2 takes the closed forms whatever is said here.
struct SplitFactorChoice {
    // The selector on the factor, without the modular proof (a factor of the split is square-free). Route Piecewise:
    // a piecewise state with this selection's estimate, certificate attempt and limits. Any other route: the secular
    // method on the factor, as Auto runs it on an input that its selector sends there.
    AutoSelection selection;
    // The all-real pass on the factor, where the dispatch ran it and it seeds every root (the route is then Secular):
    // handed to that factor's solve, which does not run the pass again.
    std::optional<RealLineSeedHint> real_line_seeds;
};
// End-to-end exact-input variant. Each nonzero square-free factor is solved by
// the same piecewise engine and no global numerical fallback is used, except where Auto's dispatch chose the factors'
// routes one by one (the constructor that takes them): a factor it sends to the secular method is solved by it.
class PreparedPiecewiseState {
    struct Impl;
    std::unique_ptr<Impl> impl_;
  public:
    explicit PreparedPiecewiseState(DensePolynomial,
                                    PiecewiseRootConfig = maintained_piecewise_config());
    // The input with its exact preparation made before this state (PreparedInput): it is taken in place of the
    // preparation this state makes at its first advance, which is the same call, where it was made with the config's
    // power_composition and was not cancelled; otherwise the state prepares for itself. The first advance must run
    // under the exact allowances the preparation was made under. `choices`, one for each factor of the preparation
    // in its order, are the routes Auto's dispatch chose (dropped where the preparation is not taken); without them
    // every factor of degree 3 or more takes piecewise under the config as it is, and none gets the config's
    // small-factor finisher.
    PreparedPiecewiseState(PreparedInput &&, PiecewiseRootConfig, std::vector<SplitFactorChoice> choices = {});
    ~PreparedPiecewiseState();
    cps_result advance(const cps_options &);
    const PiecewiseRootStatistics &statistics() const;
    std::optional<PreparedStructure> prepared_structure() const;
    // Consume this state; the original source and its proof provenance travel
    // together. No model coefficients or numerical candidate state is retained.
    CertifiedHandoff release_handoff() &&;
};
cps_result solve_prepared_piecewise_roots(const DensePolynomial &, const cps_options &,
                                        PiecewiseRootStatistics &,
                                        PiecewiseRootConfig config = maintained_piecewise_config());
} // namespace certpolysolve::detail
