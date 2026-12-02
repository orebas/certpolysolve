// Cache replacement retains a usable previous precision after ordinary C++
// allocation failures. FLINT's allocator-failure policy is independent.
#include "methods/piecewise/finishing/piecewise_finisher_source.hpp"
#include "methods/piecewise/finishing/finisher_tier_refusals.hpp"
#include <bit>
#include <cmath>
#include <span>
#include <string>
#include <certpolysolve/certpolysolve.hpp>
#include <flint/fmpq_poly.h>
#include <cstdlib>
#include <iostream>
#include <new>
#include <stdexcept>

namespace d = certpolysolve::detail;
static thread_local long remaining = -1;
void *operator new(std::size_t size) {
    if (remaining == 0) { remaining = -1; throw std::bad_alloc(); }
    if (remaining > 0) --remaining;
    if (auto *p = std::malloc(size ? size : 1)) return p;
    throw std::bad_alloc();
}
void *operator new[](std::size_t size) { return ::operator new(size); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void operator delete[](void *p, std::size_t) noexcept { std::free(p); }

static void require(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}

static_assert(!std::is_default_constructible_v<d::PiecewiseSourceCertificate>);
static_assert(!std::is_constructible_v<d::PiecewiseSourceCertificate, const d::PiecewiseFinisherSource &, d::Root &&>);
static_assert(!std::is_copy_constructible_v<d::PiecewiseSourceCertificate>);
static_assert(!std::is_move_assignable_v<d::PiecewiseSourceCertificate>);
static_assert(std::is_nothrow_move_constructible_v<d::PiecewiseSourceCertificate>);

static void require_consumed(d::PiecewiseSourceCertificate &certificate) {
    bool view_refused = false, release_refused = false;
    try { (void)certificate.proof(); } catch (const std::logic_error &) { view_refused = true; }
    try { (void)std::move(certificate).release(); } catch (const std::logic_error &) { release_refused = true; }
    require(view_refused && release_refused, "consumed source certificate remained usable");
}

static void source_certificates() {
    std::vector<d::Coefficient> coefficients(2);
    coefficients[0].real = d::Number("-1");
    coefficients[1].real = d::Number("1");
    d::PiecewiseRootStatistics statistics, other_statistics;
    d::PiecewiseFinisherSource source(coefficients, statistics), other(coefficients, other_statistics);
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    d::ComplexBall point;
    acb_one(point.value());
    auto certificate = source.certify(point.value(), options, 128);
    require(certificate.has_value(), "linear original-source certificate failed");
    require(certificate->belongs_to(source) && !certificate->belongs_to(other),
            "certificate lost its originating source identity");
    const d::Root &proof = certificate->proof();
    // Independent exact planted root: the published rectangle must contain 1.
    require(proof.count == 1 && arf_cmp_si(proof.endpoints[0].value(), 1) <= 0 &&
                arf_cmp_si(proof.endpoints[1].value(), 1) >= 0 &&
                arf_sgn(proof.endpoints[2].value()) <= 0 && arf_sgn(proof.endpoints[3].value()) >= 0,
            "source certificate misses the exact linear root");
    d::PiecewiseSourceCertificate moved(std::move(*certificate));
    require(!certificate->belongs_to(source) && moved.belongs_to(source),
            "moving a certificate left two source capabilities");
    require_consumed(*certificate);
    d::Root released = std::move(moved).release();
    require(released.count == 1 && !moved.belongs_to(source), "certificate release lost its proof or remained live");
    require_consumed(moved);

    cps_options cancelled = options;
    cancelled.cancel = [](void *) { return 1; };
    const auto before = statistics.finisher_evaluations;
    require(!source.certify(point.value(), cancelled, 256) && statistics.finisher_evaluations == before,
            "cancelled certification prepared or evaluated its source");
    acb_zero(point.value());
    require(!source.certify(point.value(), options, 128), "finisher accepted the separately handled exact zero point");
    acb_indeterminate(point.value());
    require(!source.certify(point.value(), options, 128), "nonfinite point produced a source certificate");
    acb_set_si(point.value(), 2);
    require(!source.certify(point.value(), options, 128), "root-free region produced a source certificate");

    // A double root cannot produce the singleton linear-model proof used here.
    coefficients.resize(3);
    coefficients[0].real = d::Number("1");
    coefficients[1].real = d::Number("-2");
    coefficients[2].real = d::Number("1");
    d::PiecewiseFinisherSource repeated(coefficients, other_statistics);
    acb_one(point.value());
    require(!repeated.certify(point.value(), options, 128), "multiple root produced a singleton source certificate");
}

// The compensated tier of the source (certify_binary64): (x - 3)(2x - 1)(x^2 + 1)(x + 5) = 2x^5 + 3x^4 - 30x^3 +
// 18x^2 - 32x + 15, roots 3, 1/2, i, -i, -5. From points 2^-20 off, each certificate is a rectangle of the source
// that holds its exact root and no other, the same rectangle whether its first evaluation was made ahead with the
// others' (look_ahead_binary64) or alone; a point with no root within its reach, a cancelled query, the zero point
// and a goal beyond the tier's two words give nothing, the last without preparing or charging anything.
static void compensated_tier() {
    std::vector<d::Coefficient> coefficients(6);
    const char *values[] = {"15", "-32", "18", "-30", "3", "2"};
    for (size_t j = 0; j < 6; ++j) coefficients[j].real = d::Number(values[j]);
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    const double roots[5][2] = {{3, 0}, {0.5, 0}, {0, 1}, {0, -1}, {-5, 0}};
    d::PiecewiseRootStatistics alone_statistics, ahead_statistics;
    d::PiecewiseFinisherSource alone(coefficients, alone_statistics), together(coefficients, ahead_statistics);
    std::vector<d::ComplexBall> points(5);
    std::vector<acb_srcptr> views;
    for (size_t k = 0; k < 5; ++k) {
        acb_set_d_d(points[k].value(), roots[k][0] + 0x1p-20, roots[k][1] - 0x1p-20);
        views.push_back(points[k].value());
    }
    std::vector<d::CompensatedAhead> ahead;
    together.look_ahead_binary64(views, options, 128, ahead);
    require(ahead.size() == 5, "the look-ahead lost a point");
    const auto inside = [](const d::Root &root, double re, double im) {
        return arf_cmp_d(root.endpoints[0].value(), re) <= 0 && arf_cmp_d(root.endpoints[1].value(), re) >= 0 &&
               arf_cmp_d(root.endpoints[2].value(), im) <= 0 && arf_cmp_d(root.endpoints[3].value(), im) >= 0;
    };
    for (size_t k = 0; k < 5; ++k) {
        require(ahead[k].state == d::CompensatedAhead::State::Evaluated, "the tier did not look ahead at a point");
        auto one = alone.certify_binary64(points[k].value(), options, 128);
        auto other = together.certify_binary64(points[k].value(), options, 128, &ahead[k]);
        if (!one.has_value() || !other.has_value())
            throw std::runtime_error("the compensated tier refused a simple root of a quintic: root " +
                                     std::to_string(k) + (one.has_value() ? "" : " alone") +
                                     (other.has_value() ? "" : " ahead") + ", tries " +
                                     std::to_string(alone_statistics.finisher_binary64_tries));
        require(one->belongs_to(alone) && other->belongs_to(together), "a certificate lost its source");
        const d::Root &a = one->proof(), &b = other->proof();
        require(a.count == 1 && b.count == 1, "the tier's certificate does not count one root");
        for (size_t e = 0; e < 4; ++e)
            require(arf_equal(a.endpoints[e].value(), b.endpoints[e].value()),
                    "the look-ahead changed the tier's rectangle");
        for (size_t j = 0; j < 5; ++j)
            require(inside(a, roots[j][0], roots[j][1]) == (j == k), "the tier's rectangle does not isolate its root");
    }
    // The ledger: a pass over the 6 coefficients for every evaluation made, whether a try made it or the look-ahead
    // did, and none for a try's use of a look-ahead entry; the preparation apart, the same with and without.
    // The ledger: a pass over the 6 coefficients for every evaluation made, counted once for one of a group (the
    // look-ahead's) and five times for one made alone (a try without a look-ahead, a retry), and none for a try's
    // use of a look-ahead entry; the preparation is the same with and without.
    const double tries = static_cast<double>(alone_statistics.finisher_binary64_tries);
    require(alone_statistics.finisher_binary64_asked == 5 && alone_statistics.finisher_binary64_proved == 5 &&
                ahead_statistics.finisher_binary64_proved == 5 && ahead_statistics.finisher_binary64_ahead == 5 &&
                alone_statistics.finisher_binary64_tries == ahead_statistics.finisher_binary64_tries &&
                alone_statistics.work.finisher_machine == 6.0 * 5.0 * tries &&
                ahead_statistics.work.finisher_machine == 6.0 * (5.0 + 5.0 * (tries - 5.0)) &&
                alone_statistics.work.finisher_preparation > 0 &&
                alone_statistics.work.finisher_preparation == ahead_statistics.work.finisher_preparation,
            "the tier's work is not counted as its passes");
    {
        // An entry made and never asked for is charged all the same; one used twice is charged once.
        d::PiecewiseRootStatistics statistics;
        d::PiecewiseFinisherSource source(coefficients, statistics);
        std::vector<d::CompensatedAhead> unused;
        source.look_ahead_binary64(views, options, 128, unused);
        require(statistics.work.finisher_machine == 30.0 && statistics.finisher_binary64_asked == 0,
                "look-ahead evaluations that no try used were not charged");
        const double before = statistics.work.finisher_machine;
        require(source.certify_binary64(points[1].value(), options, 128, &unused[1]).has_value() &&
                    source.certify_binary64(points[1].value(), options, 128, &unused[1]).has_value(),
                "the tier refused a point it had looked ahead at");
        // From 2^-20 off the first try fails and one retry proves: each call evaluates once more, at the retry.
        require(statistics.work.finisher_machine - before ==
                    6.0 * 5.0 * static_cast<double>(statistics.finisher_binary64_tries - 2),
                "a try that used a look-ahead entry was charged for its evaluation");
        // An entry made for another point stands for nothing: the try evaluates and is charged.
        const double other_before = statistics.work.finisher_machine;
        const auto tries_before = statistics.finisher_binary64_tries;
        require(source.certify_binary64(points[2].value(), options, 128, &unused[3]).has_value(),
                "an entry made for another point changed the tier's answer");
        require(statistics.work.finisher_machine - other_before ==
                    6.0 * 5.0 * static_cast<double>(statistics.finisher_binary64_tries - tries_before),
                "a try beside another point's entry was not charged for its own evaluation");
    }
    d::ComplexBall point;
    acb_set_d_d(point.value(), 1.5, 0.25);
    require(!alone.certify_binary64(point.value(), options, 128), "a point far from every root took a certificate");
    acb_zero(point.value());
    require(!alone.certify_binary64(point.value(), options, 128), "the zero point took a certificate");
    cps_options cancelled = options;
    cancelled.cancel = [](void *) { return 1; };
    const auto asked = alone_statistics.finisher_binary64_asked;
    require(!alone.certify_binary64(points[0].value(), cancelled, 128) &&
                alone_statistics.finisher_binary64_asked == asked, "a cancelled query asked the tier");
    d::PiecewiseRootStatistics beyond_statistics;
    d::PiecewiseFinisherSource beyond(coefficients, beyond_statistics);
    cps_options far = options;
    far.bits = 120;
    require(!beyond.certify_binary64(points[0].value(), far, 256) && beyond_statistics.finisher_binary64_asked == 0 &&
                beyond_statistics.work.finisher_machine == 0, "a goal beyond the tier's two words prepared it");
    beyond.look_ahead_binary64(views, far, 256, ahead);
    require(ahead.size() == 5 && ahead[0].state == d::CompensatedAhead::State::None &&
                beyond_statistics.work.finisher_machine == 0 && beyond_statistics.work.finisher_preparation == 0 &&
                beyond_statistics.finisher_binary64_ahead == 0, "the look-ahead ran for a goal beyond the tier");
    // Coefficients the tier cannot hold: at the one scale it gives them (the largest's), a leading coefficient
    // 10^903 times smaller is 0 in binary64, and the degree is then unknown to it. Prepared once, found
    // unavailable, and after that nothing asked and no pass charged.
    std::vector<d::Coefficient> wide(3);
    wide[0].real = d::Number("1e903");
    wide[1].real = d::Number("3");
    wide[2].real = d::Number("1");
    d::PiecewiseRootStatistics wide_statistics;
    d::PiecewiseFinisherSource unavailable(wide, wide_statistics);
    require(!unavailable.certify_binary64(points[0].value(), options, 128) &&
                wide_statistics.finisher_binary64_asked == 0 && wide_statistics.work.finisher_machine == 0,
            "a tier that cannot hold the coefficients was asked");
    const double prepared = wide_statistics.work.finisher_preparation;
    unavailable.look_ahead_binary64(views, options, 128, ahead);
    require(prepared > 0 && wide_statistics.work.finisher_preparation == prepared &&
                wide_statistics.work.finisher_machine == 0 && wide_statistics.finisher_binary64_ahead == 0 &&
                ahead[0].state == d::CompensatedAhead::State::None,
            "an unavailable tier was prepared twice or charged a pass");
}
// The tier on windows of terms (piecewise_finisher_windows.hpp). The polynomial has the 81 real roots 4^k,
// k = -40..40, and the three conjugate pairs (3/2) 4^m (3 +- 4i) / 5, m = -20, 0, 20: exact rational coefficients
// whose sizes span 2^3280, far beyond binary64's range, so the tier on the whole polynomial is unavailable. Every
// root is well separated from the others (by its own modulus or more). Checked against the exact roots:
// - with windows the source proves every root from a point 2^-30 off, each rectangle holding its root and no other
//   (compared exactly), and meeting the goal; without them it proves none and asks nothing;
// - the first evaluations made ahead for a group of points give the same rectangles;
// - with a window of 30 bits what is left out is far above what a proof allows: whatever is published must still
//   hold its root alone, and nothing is where the goal's rectangle is 2^-58 wide;
// - a rectangle moved out of its cell is not published; an absolute tolerance is declined.
namespace {
struct ExactRoot {
    d::Rational re, im;
};
struct RationalPolynomial {
    fmpq_poly_t value_;
    RationalPolynomial() { fmpq_poly_init(value_); }
    ~RationalPolynomial() { fmpq_poly_clear(value_); }
    RationalPolynomial(const RationalPolynomial &) = delete;
    RationalPolynomial &operator=(const RationalPolynomial &) = delete;
    fmpq_poly_struct *value() { return value_; }
};
// lo <= x <= hi for the exact x.
bool between(const arf_t lo, const arf_t hi, const fmpq_t x) {
    d::Rational end;
    arf_get_fmpq(end.value(), lo);
    if (fmpq_cmp(end.value(), x) > 0) return false;
    arf_get_fmpq(end.value(), hi);
    return fmpq_cmp(x, end.value()) <= 0;
}
bool holds(const d::Root &root, const ExactRoot &z) {
    return between(root.endpoints[0].value(), root.endpoints[1].value(), z.re.value()) &&
           between(root.endpoints[2].value(), root.endpoints[3].value(), z.im.value());
}
} // namespace
static void windows_of_terms() {
    std::vector<ExactRoot> roots;
    RationalPolynomial product;
    fmpq_poly_one(product.value());
    const auto times = [&](const fmpq_poly_t factor) { fmpq_poly_mul(product.value(), product.value(), factor); };
    d::Rational four_to, value;
    for (int k = -40; k <= 40; ++k) {
        fmpq_set_si(four_to.value(), 1, 1);
        fmpq_mul_2exp(four_to.value(), four_to.value(), k > 0 ? static_cast<flint_bitcnt_t>(2 * k) : 0);
        fmpq_div_2exp(four_to.value(), four_to.value(), k < 0 ? static_cast<flint_bitcnt_t>(-2 * k) : 0);
        ExactRoot z;
        fmpq_set(z.re.value(), four_to.value());
        RationalPolynomial factor;
        fmpq_poly_set_coeff_si(factor.value(), 1, 1);
        fmpq_neg(value.value(), four_to.value());
        fmpq_poly_set_coeff_fmpq(factor.value(), 0, value.value());
        times(factor.value());
        roots.push_back(std::move(z));
        if (k == -20 || k == 0 || k == 20) {
            // a = (3/2) 4^k: the pair a (3 +- 4i) / 5, of x^2 - (6a/5) x + a^2.
            d::Rational a, part;
            fmpq_set_si(part.value(), 3, 2);
            fmpq_mul(a.value(), four_to.value(), part.value());
            RationalPolynomial pair;
            fmpq_poly_set_coeff_si(pair.value(), 2, 1);
            fmpq_set_si(part.value(), -6, 5);
            fmpq_mul(value.value(), a.value(), part.value());
            fmpq_poly_set_coeff_fmpq(pair.value(), 1, value.value());
            fmpq_mul(value.value(), a.value(), a.value());
            fmpq_poly_set_coeff_fmpq(pair.value(), 0, value.value());
            times(pair.value());
            for (const int sign : {1, -1}) {
                ExactRoot w;
                fmpq_set_si(part.value(), 3, 5);
                fmpq_mul(w.re.value(), a.value(), part.value());
                fmpq_set_si(part.value(), 4 * sign, 5);
                fmpq_mul(w.im.value(), a.value(), part.value());
                roots.push_back(std::move(w));
            }
        }
    }
    const slong degree = fmpq_poly_degree(product.value());
    require(degree == static_cast<slong>(roots.size()) && degree == 87, "the planted polynomial has another degree");
    std::vector<d::Coefficient> coefficients(static_cast<size_t>(degree) + 1);
    for (slong j = 0; j <= degree; ++j) {
        fmpq_poly_get_coeff_fmpq(value.value(), product.value(), j);
        char *text = fmpq_get_str(nullptr, 10, value.value());
        coefficients[static_cast<size_t>(j)].real = d::Number(text);
        flint_free(text);
    }
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    // A point 2^-30 off each root, in both parts.
    std::vector<d::ComplexBall> points(roots.size());
    std::vector<acb_srcptr> views;
    for (size_t k = 0; k < roots.size(); ++k) {
        d::RealBall re, im;
        arb_set_fmpq(re.value(), roots[k].re.value(), 256);
        arb_set_fmpq(im.value(), roots[k].im.value(), 256);
        acb_set_arb_arb(points[k].value(), re.value(), im.value());
        d::ComplexBall shift;
        acb_set_d_d(shift.value(), 1 + 0x1p-30, 0x1p-30);
        acb_mul(points[k].value(), points[k].value(), shift.value(), 256);
        acb_get_mid(points[k].value(), points[k].value());
        views.push_back(points[k].value());
    }
    const auto alone_among = [&](const d::Root &proof, size_t k, const char *what) {
        for (size_t j = 0; j < roots.size(); ++j) require(holds(proof, roots[j]) == (j == k), what);
    };
    d::PiecewiseRootStatistics plain_statistics, statistics, ahead_statistics;
    d::PiecewiseFinisherSource plain(coefficients, plain_statistics), source(coefficients, statistics, true),
        together(coefficients, ahead_statistics, true);
    std::vector<d::CompensatedAhead> ahead;
    together.look_ahead_binary64(views, options, 128, ahead);
    require(ahead.size() == roots.size(), "the look-ahead lost a point");
    for (size_t k = 0; k < roots.size(); ++k) {
        require(!plain.certify_binary64(points[k].value(), options, 128),
                "the tier on the whole polynomial proved a root of coefficients it cannot hold");
        auto one = source.certify_binary64(points[k].value(), options, 128);
        require(one.has_value(), "the tier on a window refused a well-separated root");
        const d::Root &proof = one->proof();
        require(proof.count == 1 && one->belongs_to(source) && d::meets_goal(proof, options, 128),
                "a window's certificate is not one root of its source at the goal");
        alone_among(proof, k, "a window's rectangle does not hold exactly its own root");
        require(ahead[k].state == d::CompensatedAhead::State::Evaluated, "the look-ahead made nothing at a point");
        auto other = together.certify_binary64(points[k].value(), options, 128, &ahead[k]);
        require(other.has_value(), "the tier on a window refused a root it had looked ahead at");
        for (size_t e = 0; e < 4; ++e)
            require(arf_equal(proof.endpoints[e].value(), other->proof().endpoints[e].value()),
                    "the look-ahead changed a window's rectangle");
        // The ball certificate at the same point proves the same root.
        auto ball = source.certify(points[k].value(), options, 128);
        if (ball) alone_among(ball->proof(), k, "the ball certificate and the window disagree on the root");
    }
    require(plain_statistics.finisher_binary64_asked == 0 && plain_statistics.finisher_window_cells == 0,
            "a source without windows asked a tier it does not have");
    require(statistics.finisher_binary64_proved == roots.size() && statistics.finisher_window_cells > 0 &&
                statistics.finisher_window_withheld == 0 && statistics.work.finisher_machine > 0 &&
                statistics.finisher_binary64_tries == ahead_statistics.finisher_binary64_tries,
            "the windows' proofs, cells or passes are not counted");
    // A pass costs its window's terms: far fewer than the 88 coefficients a try.
    require(statistics.work.finisher_machine <
                5.0 * 88.0 * static_cast<double>(statistics.finisher_binary64_tries) / 2,
            "a window's pass was charged the whole polynomial");
    // A window of 30 bits: what it leaves out is about 2^-30 of the largest term, against a rectangle 2^-58 wide.
    {
        d::PiecewiseRootStatistics narrow_statistics;
        d::FinisherWindows narrow(coefficients, narrow_statistics, 30);
        require(narrow.available(), "the narrow windows have no envelope");
        size_t published = 0;
        for (size_t k = 0; k < roots.size(); ++k) {
            auto place = narrow.place(points[k].value(), 128);
            if (!place.cell) continue;
            d::Root proved;
            d::CompensatedRetry retry;
            if (!place.cell->tier->certify_first(proved, place.w.value(), options, 128, nullptr, nullptr, retry))
                continue;
            const auto out = narrow.published(proved, *place.cell, options, 128);
            if (!out) continue;
            ++published;
            alone_among(*out, k, "a narrow window published a rectangle that does not hold its root alone");
        }
        // Where the window still holds every term (the smallest and the largest roots' cells) nothing is left out.
        require(published < roots.size() / 2, "30-bit windows proved most roots: what they leave out is not counted");
    }
    // A rectangle outside its cell is not published, and an absolute tolerance is declined.
    {
        d::PiecewiseRootStatistics window_statistics;
        d::FinisherWindows windows(coefficients, window_statistics);
        const size_t k = 40; // the root 1
        auto place = windows.place(points[k].value(), 128);
        require(place.cell && place.cell->tier, "the root 1 has no cell");
        d::Root proved;
        d::CompensatedRetry retry;
        bool ok = place.cell->tier->certify_first(proved, place.w.value(), options, 128, nullptr, nullptr, retry);
        if (!ok && retry.available) ok = place.cell->tier->certify_again(proved, retry, options, 128, nullptr, retry);
        require(ok && windows.published(proved, *place.cell, options, 128).has_value(),
                "the root 1 was not proved in its cell");
        d::Root moved = proved;
        acb_mul_2exp_si(moved.box.value(), moved.box.value(), 3);
        require(!windows.published(moved, *place.cell, options, 128),
                "a rectangle eight times farther out than its cell was published");
        cps_options absolute = options;
        absolute.absolute_tolerance = d::Number("1/1024");
        require(!source.certify_binary64(points[k].value(), absolute, 128),
                "a window's tier was asked under an absolute tolerance");
    }
    // A look-ahead entry stands only for the cell whose tier made it. A source keeps a tier a cell, and the tier
    // knows an entry by its binary64 point alone, so a point of another cell whose quotient by that cell's rho has
    // the same bits would take it. Made here: z_a = w_b rho_a, whose quotient by its own cell's rho is w_b to the
    // bit; looked ahead at in its cell and then offered to the certificate at z_b. The certificate must do as it
    // does with no entry: the same rectangle, and its first pass made and charged.
    {
        d::PiecewiseRootStatistics place_statistics;
        d::FinisherWindows windows(coefficients, place_statistics);
        const auto bits_of = [](const arb_t x) { return std::bit_cast<uint64_t>(arf_get_d(arb_midref(x), ARF_RND_NEAR)); };
        size_t checked = 0;
        for (const size_t b : {size_t(5), size_t(40), size_t(70)}) {
            auto at_b = windows.place(points[b].value(), 128);
            require(at_b.cell != nullptr, "a root has no cell");
            const slong octave_b = at_b.cell->octave;
            const int depth_b = at_b.cell->depth;
            const int64_t half_b = at_b.cell->half;
            d::ComplexBall w_b;
            acb_set_d_d(w_b.value(), arf_get_d(arb_midref(acb_realref(at_b.w.value())), ARF_RND_NEAR),
                        arf_get_d(arb_midref(acb_imagref(at_b.w.value())), ARF_RND_NEAR));
            // Another cell whose rho gives a point of that cell.
            bool found = false;
            for (size_t a = 0; a < roots.size() && !found; ++a) {
                auto at_a = windows.place(points[a].value(), 128);
                if (!at_a.cell || (at_a.cell->octave == octave_b && at_a.cell->depth == depth_b && at_a.cell->half == half_b))
                    continue;
                const slong octave_a = at_a.cell->octave;
                const int depth_a = at_a.cell->depth;
                const int64_t half_a = at_a.cell->half;
                d::ComplexBall z_a;
                acb_mul_arb(z_a.value(), w_b.value(), at_a.cell->rho.value(), 512);
                require(acb_is_exact(z_a.value()), "w_b rho_a is not exact at 512 bits");
                auto back = windows.place(z_a.value(), 128);
                if (!back.cell || back.cell->octave != octave_a || back.cell->depth != depth_a || back.cell->half != half_a ||
                    bits_of(acb_realref(back.w.value())) != bits_of(acb_realref(w_b.value())) ||
                    bits_of(acb_imagref(back.w.value())) != bits_of(acb_imagref(w_b.value())))
                    continue;
                found = true;
                d::PiecewiseRootStatistics offered_statistics, alone_statistics;
                d::PiecewiseFinisherSource offered(coefficients, offered_statistics, true),
                    alone(coefficients, alone_statistics, true);
                std::vector<d::CompensatedAhead> entry;
                const std::vector<acb_srcptr> one{z_a.value()};
                offered.look_ahead_binary64(one, options, 128, entry);
                require(entry.size() == 1 && entry[0].state != d::CompensatedAhead::State::None,
                        "the look-ahead made nothing at the made point");
                const double charged_before = offered_statistics.work.finisher_machine;
                const auto with = offered.certify_binary64(points[b].value(), options, 128, &entry[0]);
                const double charged = offered_statistics.work.finisher_machine - charged_before;
                const auto without = alone.certify_binary64(points[b].value(), options, 128);
                require(without.has_value(), "the tier on a window refused a well-separated root");
                require(with.has_value(), "another cell's look-ahead entry made the certificate fail");
                for (size_t e = 0; e < 4; ++e)
                    require(arf_equal(with->proof().endpoints[e].value(), without->proof().endpoints[e].value()),
                            "another cell's look-ahead entry changed a window's rectangle");
                require(charged == alone_statistics.work.finisher_machine,
                        "another cell's look-ahead entry was taken for this cell's first pass");
                ++checked;
            }
            require(found, "no other cell's rho gives a point of that cell with the same quotient");
        }
        require(checked == 3, "the cells' look-ahead entries were not all checked");
    }
    std::cout << "windows of terms: " << roots.size() << " roots of coefficients spanning 2^3280 proved in "
              << statistics.finisher_window_cells << " cells, each rectangle with its root alone\n";
}
// The look-ahead on windows makes each cell's points together, though they come apart (look_ahead_binary64), and
// changes nothing else. The coefficients are 2^-(k^2), k = 0..60 (heights on a parabola, so there is no tier on the
// whole polynomial, and a cell's window is a few tens of terms about its radius). Each order of points below is
// looked ahead in one call and one point a call; the two must agree in every entry (bit for bit), charge, cell
// prepared and preparation charge, so grouping moves no counter but the groups:
// - two cells' points in turn: two groups in one call, where runs of one cell would make 32;
// - ten cells' points in turn, more than the windows keep, so a group must be evaluated before its cell is dropped;
// - the first order with a point that has no cell (zero) in the middle, which ends the groups before it.
static bool same_entry(const d::CompensatedAhead &a, const d::CompensatedAhead &b) {
    const auto same = [](double x, double y) { return std::bit_cast<uint64_t>(x) == std::bit_cast<uint64_t>(y); };
    const auto &u = a.evaluation, &v = b.evaluation;
    const auto &g = a.geometry, &h = b.geometry;
    return a.state == b.state && same(a.x_re, b.x_re) && same(a.x_im, b.x_im) && a.precision == b.precision &&
           a.maker == b.maker && same(a.second, b.second) && u.ok == v.ok && same(u.value_re, v.value_re) &&
           same(u.value_im, v.value_im) && same(u.correction_re, v.correction_re) &&
           same(u.correction_im, v.correction_im) && same(u.slope_re, v.slope_re) &&
           same(u.slope_im, v.slope_im) && same(u.value_error, v.value_error) &&
           same(u.slope_error, v.slope_error) && same(u.modulus, v.modulus) &&
           same(u.amplification, v.amplification) && g.ok == h.ok && same(g.step, h.step) &&
           same(g.step_error, h.step_error) && same(g.slope_lower, h.slope_lower) && same(g.r, h.r) &&
           same(g.reach_out, h.reach_out) && same(g.z_re_hi, h.z_re_hi) && same(g.z_re_lo, h.z_re_lo) &&
           same(g.z_im_hi, h.z_im_hi) && same(g.z_im_lo, h.z_im_lo);
}
static void grouped_look_ahead() {
    std::vector<d::Coefficient> coefficients(61);
    for (int k = 0; k <= 60; ++k)
        coefficients[static_cast<size_t>(k)].real = d::Number("1@" + std::to_string(-k * k));
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    // A point at log2 r = `scale`, at angle j.
    const auto point = [](d::ComplexBall &z, double scale, int j) {
        const double r = std::exp2(scale), angle = 0.4 + 0.39 * j;
        acb_set_d_d(z.value(), r * std::cos(angle), r * std::sin(angle));
    };
    const auto check = [&](const std::vector<acb_srcptr> &views, uint64_t groups, const char *what) {
        d::PiecewiseRootStatistics together_statistics, apart_statistics;
        d::PiecewiseFinisherSource together(coefficients, together_statistics, true),
            apart(coefficients, apart_statistics, true);
        std::vector<d::CompensatedAhead> ahead, one;
        together.look_ahead_binary64(views, options, 128, ahead);
        require(ahead.size() == views.size() && together_statistics.finisher_binary64_groups == groups &&
                    together_statistics.finisher_window_cells > 0, what);
        for (size_t k = 0; k < views.size(); ++k) {
            apart.look_ahead_binary64(std::span<const acb_srcptr>(&views[k], 1), options, 128, one);
            require(one.size() == 1 && same_entry(ahead[k], one[0]), "the grouping changed a look-ahead entry");
        }
        require(together_statistics.finisher_binary64_ahead == apart_statistics.finisher_binary64_ahead &&
                    together_statistics.work.finisher_machine == apart_statistics.work.finisher_machine &&
                    together_statistics.finisher_window_cells == apart_statistics.finisher_window_cells &&
                    together_statistics.work.finisher_preparation == apart_statistics.work.finisher_preparation,
                "the grouping changed the look-ahead's charge or the cells it prepared");
    };
    std::vector<d::ComplexBall> points(33);
    std::vector<acb_srcptr> views;
    for (int j = 0; j < 32; ++j) point(points[static_cast<size_t>(j)], j % 2 ? 20.3 : 10.3, j);
    for (int j = 0; j < 32; ++j) views.push_back(points[static_cast<size_t>(j)].value());
    check(views, 2, "two cells' points in turn were not two groups");
    views.insert(views.begin() + 16, points[32].value()); // the zero point
    check(views, 4, "a point without a cell did not end the groups before it");
    std::vector<d::ComplexBall> cycle(30);
    views.clear();
    for (int j = 0; j < 30; ++j) point(cycle[static_cast<size_t>(j)], 10.3 + 6 * (j % 10), j);
    for (const auto &z : cycle) views.push_back(z.value());
    check(views, 30, "a group outlived the cells the windows keep");
    std::cout << "grouped look-ahead: one entry, charge and cell a point, in whatever order the points come\n";
}
// A representable whole coefficient array on each side of the evaluator's
// exponent cutoff. The exact positive root has |z|^1024 = 2^exponent.
static void ball_overflow_window() {
    d::FinisherTierRefusals refusals;
    const d::FinisherTierRefusals::Point first{2.25, 0}, moved{1.75, 0};
    refusals.remember(3, first, true);
    refusals.remember(5, first, true);
    // A normal batch at the same rung can replace a refusal between two
    // closing cohorts. Its new point has no witnessed overflow.
    refusals.remember(3, moved, false);
    require(*refusals.last_point(3) == moved && !refusals.last_overflowed(3) &&
                *refusals.last_point(5) == first && refusals.last_overflowed(5),
            "a different point or owner's range failure was reused");
    refusals.clear();
    refusals.remember(5, first, false);
    require(!refusals.last_overflowed(5), "an earlier goal or precision left an overflow at a reused owner");
    constexpr slong degree = 1024;
    cps_options options;
    options.goal = CPS_ROOT_APPROXIMATION;
    options.bits = 53;
    for (const int exponent : {1023, 1025}) {
        std::vector<d::Coefficient> coefficients(degree + 1);
        coefficients.front().real = d::Number("-1@" + std::to_string(exponent));
        coefficients.back().real = d::Number("1");
        d::PiecewiseRootStatistics stats;
        d::PiecewiseFinisherSource source(coefficients, stats, true);
        d::RealBall root;
        arb_one(root.value());
        arb_mul_2exp_si(root.value(), root.value(), exponent);
        arb_root_ui(root.value(), root.value(), degree, 320);
        d::ComplexBall point, zero;
        arb_set(acb_realref(point.value()), root.value());
        std::array<acb_srcptr, 1> points{point.value()};
        std::vector<d::CompensatedAhead> ahead;
        source.look_ahead_binary64(points, options, 128, ahead);
        const bool overflow = source.whole_range_failure(&ahead.front(), point.value(), 128);
        require(overflow == (exponent > 1024), "whole-array overflow cause disagrees with exact exponent");
        d::ComplexBall invalid;
        acb_indeterminate(invalid.value());
        require(!source.whole_range_failure(&ahead.front(), zero.value(), 128) &&
                    !source.whole_range_failure(&ahead.front(), invalid.value(), 128) &&
                    !source.whole_range_failure(&ahead.front(), point.value(), 256),
                "overflow look-ahead was reused for a different point or precision");
        if (!overflow) continue;
        require(!source.certify_binary64(point.value(), options, 128, &ahead.front()) &&
                    stats.finisher_window_cells == 0, "whole-array refusal acquired an early window");
        auto accepts = [&](d::PiecewiseSourceCertificate proof) {
            const d::Root &r = proof.proof();
            require(proof.belongs_to(source) && r.count == 1 && r.multiplicity == 1 &&
                    arb_contains(acb_realref(r.box.value()), root.value()) &&
                    arb_contains_zero(acb_imagref(r.box.value())) && d::meets_goal(r, options, 128),
                    "the range window failed its independent positive-root or width check");
            return true;
        };
        require(!source.try_ball_window(point.value(), options, 128, 0, accepts) &&
                    stats.finisher_window_cells == 0 && stats.ball_window_attempts == 0 &&
                    stats.ball_window_price_refusals == 1, "an unpaid window was purchased");
        const double budget = std::numeric_limits<double>::infinity();
        require(source.try_ball_window(point.value(), options, 128, budget, accepts) &&
                    stats.finisher_window_cells == 1 && stats.ball_window_attempts == 1 &&
                    stats.ball_window_admitted == 1, "an affordable original-source window failed");
        // At this displaced point the first Newton step leaves quadratic
        // error of order degree * 2^-52. A second step fits a 53-bit box.
        d::ComplexBall displaced;
        arb_mul_2exp_si(acb_realref(displaced.value()), root.value(), -26);
        acb_add(displaced.value(), displaced.value(), point.value(), 128);
        const double work_before = stats.work.finisher_machine;
        require(source.try_ball_window(displaced.value(), options, 128, budget, accepts) &&
                    stats.ball_window_attempts == 3 && stats.ball_window_admitted == 2 &&
                    stats.work.finisher_machine - work_before == 2 * 5 * (degree + 1),
                "the extra compensated pass failed its original-root check or work price");
        // A valid root box may be refused by the owner's ordinary identity or
        // overlap test. That retirement is cached even though the proof passed.
        auto refuses = [](d::PiecewiseSourceCertificate) { return false; };
        require(!source.try_ball_window(point.value(), options, 128, budget, refuses) &&
                    !source.try_ball_window(point.value(), options, 128, budget, accepts) &&
                    stats.ball_window_attempts == 4 && stats.ball_window_closed == 1 &&
                    stats.finisher_window_cells == 1, "a refused cell was rebuilt or asked twice");

        d::PiecewiseRootStatistics limited_stats;
        d::PiecewiseFinisherSource limited(coefficients, limited_stats, true);
        limited.look_ahead_binary64(points, options, 128, ahead);
        const auto accept_limited = [&](d::PiecewiseSourceCertificate proof) {
            return proof.belongs_to(limited) && arb_contains(acb_realref(proof.proof().box.value()), root.value());
        };
        require(limited.try_ball_window(point.value(), options, 128, budget, accept_limited),
                "could not prepare the price-limited original-source cell");
        d::PiecewiseWork first_pass;
        first_pass.finisher = 3 * d::operation_weight(128);
        first_pass.finisher_machine = 5 * (degree + 1);
        // One unit allows rounding of differences in the accumulated ledger.
        // It cannot pay for the second pass over 1,025 retained terms.
        require(!limited.try_ball_window(displaced.value(), options, 128, d::counted_work(first_pass) + 1,
                                         accept_limited) &&
                    limited_stats.ball_window_attempts == 2 && limited_stats.ball_window_admitted == 1 &&
                    limited_stats.ball_window_price_refusals == 1 && limited_stats.ball_window_closed == 1,
                "an unaffordable second original-source pass was taken or returned a proof");
    }
}

int main() {
    certpolysolve::ThreadScope lifetime;
    try {
        source_certificates();
        compensated_tier();
        windows_of_terms();
        grouped_look_ahead();
        ball_overflow_window();
        std::vector<d::Coefficient> coefficients(17);
        for (size_t j = 0; j < coefficients.size(); ++j) {
            coefficients[j].real = d::Number(std::to_string(static_cast<int>(j % 7) - 3) + "/" +
                                             std::to_string(2 * j + 5));
            coefficients[j].imag = d::Number(std::to_string(static_cast<int>(j % 5) - 2) + "/" +
                                             std::to_string(2 * j + 7));
        }
        d::ComplexBall point, reference128, derivative128, reference256, derivative256;
        acb_set_d_d(point.value(), .5, .25);
        d::PiecewiseRootStatistics reference_statistics;
        d::PiecewiseFinisherSource reference(coefficients, reference_statistics);
        require(reference.evaluate(reference128.value(), derivative128.value(), point.value(), 128),
                "reference evaluation at 128 bits failed");
        require(reference.evaluate(reference256.value(), derivative256.value(), point.value(), 256),
                "reference evaluation at 256 bits failed");
        unsigned failures = 0, completed = 0;
        for (long fault = 0; fault < 16; ++fault) {
            d::PiecewiseRootStatistics statistics;
            d::PiecewiseFinisherSource source(coefficients, statistics);
            d::ComplexBall value, derivative;
            require(source.evaluate(value.value(), derivative.value(), point.value(), 128),
                    "initial cache preparation failed");
            bool failed = false;
            try {
                remaining = fault;
                const bool finite = source.evaluate(value.value(), derivative.value(), point.value(), 256);
                remaining = -1;
                require(finite, "successful replacement refused a finite point");
                ++completed;
            } catch (const std::bad_alloc &) {
                remaining = -1;
                failed = true;
                ++failures;
            }
            const double preparation_before_reuse = statistics.work.finisher_preparation;
            require(source.evaluate(value.value(), derivative.value(), point.value(), 128),
                    "old precision could not be reused after replacement");
            require(acb_equal(value.value(), reference128.value()) &&
                        acb_equal(derivative.value(), derivative128.value()),
                    "old-precision cache changed its enclosure");
            if (failed)
                require(statistics.work.finisher_preparation == preparation_before_reuse,
                        "failed replacement discarded the retained precision's cache");
            require(source.evaluate(value.value(), derivative.value(), point.value(), 256),
                    "replacement could not be retried");
            require(acb_equal(value.value(), reference256.value()) &&
                        acb_equal(derivative.value(), derivative256.value()),
                    "retried cache changed its enclosure");
        }
        require(failures >= 3 && completed > 0, "fault injection missed cache allocations or completion");
        std::cout << failures << " refused cache replacements; " << completed
                  << " replacements beyond the injected fault; old/new precision enclosures preserved\n";
    } catch (const std::exception &error) {
        remaining = -1;
        std::cerr << error.what() << '\n';
        return 1;
    }
}
