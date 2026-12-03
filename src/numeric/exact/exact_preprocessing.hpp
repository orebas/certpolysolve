#pragma once
#include "input/coefficients/polynomial_input.hpp"
#include "numeric/exact/exact_complex.hpp"
#include "numeric/exact/modular_squarefree.hpp"
#include "numeric/exact/preparation_diagnostics.hpp"
#include <optional>

namespace certpolysolve::detail {
struct IntegerFactor {
    IntegerPolynomial polynomial;
    uint64_t multiplicity = 1;
};
// Shared with the regular driver; the conversion preserves exact input and
// charges denominator expansion against the caller's existing algebra budget.
bool streamed_real_polynomial(IntegerPolynomial &, std::span<const Coefficient>, const cps_options &,
                              PreparationDiagnostic * = nullptr);
std::vector<IntegerFactor> squarefree_factors(const IntegerPolynomial &);
// Word operations charged to exact_operations for squarefree_factors: a
// gcd of p and p' costs about (n + 1)^2 products of coefficient-sized words.
// FLINT's factorisation cannot be cancelled, so this charge is what bounds it
// (principled audit, fix 14).
uint64_t squarefree_effort(const IntegerPolynomial &);

struct ExactInputFactor {
    DensePolynomial polynomial;
    uint64_t multiplicity = 1;
    // The original nonzero factor is polynomial(x^power)^multiplicity.
    // A nontrivial power always has a proved nonzero constant coefficient.
    ulong power = 1;
};
// What the steps of a preparation computed, kept as they were computed for a method that makes the identical calls on
// the same coefficients under the same options (SolveState::Impl::preprocess takes each in place of its own call, and
// so prepares the same factor states). They are q's, where the nonzero part was prepared as q(x^power). A product is
// absent where its step did not run, or was cancelled.
struct PreparationProducts {
    ulong power = 1;
    // squarefree_modular on q's coefficients as written.
    std::optional<ModularSquarefreeResult> proof;
    // streamed_real_polynomial on q: whether it imported, with the import and its diagnostic.
    std::optional<bool> imported;
    IntegerPolynomial import;
    PreparationDiagnostic import_diagnostic;
    // squarefree_factors on that import, as returned.
    std::optional<std::vector<IntegerFactor>> integer_factors;
    // exact_complex_factors on q.
    std::optional<GaussianDecomposition> gaussian;
};
struct SquarefreePreparation {
    std::vector<ExactInputFactor> factors;
    uint64_t zero_order = 0;
    bool nonzero_squarefree = false;
    bool cancelled = false;
    std::string status;
    PreparationProducts products;
    bool available() const { return nonzero_squarefree || !factors.empty(); }
};
// A successful modular test returns the original nonzero polynomial implicitly,
// without expanding compressed coefficients or allocating an owned copy.
// Otherwise return exact square-free factors of the nonzero part, or an honest
// unavailable result. A failed modular test does not establish repeated roots.
SquarefreePreparation prepare_squarefree_input(const DensePolynomial &, const cps_options &,
                                               bool power_composition = false);

class SolveState;
class PreparedPiecewiseState;
// An exact coefficient input with its preparation, made together and handed on together: a method given both cannot
// be given the preparation of another polynomial (as CertifiedHandoff binds proofs to their source). Move-only; only
// the two methods that take one read its parts.
class PreparedInput {
    friend class SolveState;
    friend class PreparedPiecewiseState;
    DensePolynomial input_;
    SquarefreePreparation preparation_;
    bool power_composition_ = false;
    uint64_t elapsed_ns_ = 0;
    PreparedInput() = default;
  public:
    // prepare_squarefree_input on `input`, timed. The options are the call's: the method that takes the result must
    // run under the same exact allowances.
    static PreparedInput make(DensePolynomial input, const cps_options &, bool power_composition);
    // Factor `index` of a prepared input as an input of its own, proved square-free: a factor of the exact
    // square-free decomposition is square-free. For a factor with power 1 (std::logic_error otherwise: the factor
    // polynomial is then q with the factor q(x^power)).
    static PreparedInput factor(const PreparedInput &whole, size_t index);
    PreparedInput(PreparedInput &&) = default;
    PreparedInput &operator=(PreparedInput &&) = default;
    PreparedInput(const PreparedInput &) = delete;
    PreparedInput &operator=(const PreparedInput &) = delete;
    const DensePolynomial &input() const { return input_; }
    const SquarefreePreparation &preparation() const { return preparation_; }
    uint64_t elapsed_ns() const { return elapsed_ns_; }
};
} // namespace certpolysolve::detail
