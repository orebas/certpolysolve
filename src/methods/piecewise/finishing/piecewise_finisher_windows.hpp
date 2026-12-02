#pragma once
// The compensated tier on a window of the source's terms (PiecewiseRootConfig::finisher_windows).
//
// CompensatedCertificate holds every coefficient at one binary64 scale: it is unavailable for a polynomial whose
// coefficients span more than binary64's range (1/sqrt(k!), sqrt(binomial(n,k))), and where it is available every
// pass goes over all n + 1 of them. But at a point of modulus r only the terms whose size |A_j| r^j is within some
// bits of the largest matter. Take a cell of radii r_lo <= |z| <= r_hi, a dyadic number rho (taken near the cell's
// middle; the proof asks nothing of where it lies) and a range l..u of exponents (the window). Then, for z != 0,
//     P(z) / z^l = q(z / rho) + E(z),   q(w) = sum_(k=0)^(u-l) A_(l+k) rho^k w^k,
//     E(z) = sum_(j<l) A_j z^(j-l) + sum_(j>u) A_j z^(j-l),
//     |E(z)| <= eps = sum_(j<l) |A_j| r_lo^(j-l) + sum_(j>u) |A_j| r_hi^(j-l)   on the cell:
// a term of the first sum decreases with |z| and one of the second increases. The tier built on q with eps as its
// bound on a function left out (CompensatedCertificate's `omitted`) proves, for f(w) = q(w) + E(rho w), exactly one
// zero of f in a rectangle of the w plane, provided |E(rho w)| <= eps on the closed disk its test used; that disk
// lies within four times the rectangle's box's larger radius of the box's midpoint (the class's contract), so it is
// checked to lie in r_lo / rho <= |w| <= r_hi / rho. Then f(w) = P(rho w) / (rho w)^l there, and z^l has no zero
// in the cell: the rectangle times rho holds exactly one root of P. This is the statement of the finisher's other
// certificates (PiecewiseFinisherSource::certify, certify_binary64), about the same P, and it is admitted as they
// are.
//
// What is rigorous and what only chooses. The cell (a dyadic piece of the scale of log2 r), rho and the window are
// chosen in binary64 from the coefficient envelope's heights; nothing is proved about the choice. The proof uses
// the exact numbers they lead to: r_lo and r_hi (dyadic), rho (dyadic), the balls A_(l+k) rho^k at 159 bits, and
// eps from the envelope's bound (CoefficientEnvelope::bound: the number of terms times a power of two at or above
// the largest, in ball arithmetic), which holds for every polynomial in the coefficient balls.
//
// The rectangle's way back. The tier publishes, in w, a box that holds the square of half-width h about the
// centre z1 of its test and lies in the square of half-width 5h/4 about it (its own check), and it has proved one
// zero of f in the disk of radius h about z1 and no other in the disk of radius 2h. The box times rho, as a ball at
// the round's precision and 64 bits, holds rho times that box; published at the round's precision it is checked to
// lie in that ball widened by 2^-20 of its radius, so every point of it is within 5/4 (1 + 2^-19) rho h of rho z1
// in each coordinate, sqrt(2) times that in modulus: under 1.77 rho h, inside the disk of radius 2 rho h. (The
// product's own rounding is inside the 2^-19: the tier's box has distinct ends at the round's precision, so its
// radius is at least 2^-(bits+1) of its midpoint, the product's midpoint is rounded 64 bits beyond that, and its
// radius is rounded up by under 2^-28 of itself.) So the published rectangle holds the root and no other.
//
// Cost. A pass at a point costs the window's terms, not the degree's: for coefficients 1/sqrt(k!) of degree 16,384
// about 3,000 of them (4,500 at most), for sqrt(binomial(n,k)) about 1,900; for coefficients of one size the window
// is the whole polynomial and nothing is gained. A cell is prepared once (its balls and the tier's own pass) and
// kept while it is among the few used last.
#include "certify/attempts/compensated_certificate.hpp"
#include "core/cover.hpp"
#include "core/dovetail.hpp"
#include "core/number.hpp"
#include "core/query.hpp"
#include "core/raii.hpp"
#include "core/telemetry.hpp"
#include "methods/piecewise/piecewise_statistics.hpp"
#include "numeric/arithmetic/machine_arithmetic.hpp"
#include "numeric/models/coefficient_envelope.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <list>
#include <optional>
#include <vector>

namespace certpolysolve::detail {
class FinisherWindows {
  public:
    // A cell and what was prepared for it.
    struct Cell {
        // The cell in the search's own numbers: log2 r from octave + half / 2^(depth + 1), over a width of
        // 2^-depth (an even `half` is a piece of the octave's halving, an odd one lies across two).
        slong octave = 0;
        int depth = 0;
        int64_t half = 0;
        // The window l..u, the centre rho (exact) and the cell's radii over rho: the inner from above, the outer
        // from below.
        slong lower = 0, upper = 0;
        RealBall rho;
        Float inner, outer;
        // Empty where the tier is unavailable for the window's polynomial.
        std::optional<CompensatedCertificate> tier;
        // First-round ball-pass trials retain failed cells as well as useful
        // cells. The ordinary window policy ignores this field.
        bool ball_trial_closed = false;
        uint64_t terms() const { return static_cast<uint64_t>(upper - lower + 1); }
        // The cell's own name among these windows' cells (what find tells cells apart by): what a look-ahead entry
        // made by `tier` is marked with. A pointer would not do: a cell that is dropped gives its place to another.
        std::array<int64_t, 3> identity() const { return {static_cast<int64_t>(octave), depth, half}; }
    };
    // The cells kept: those asked for last (place, cached_place's hit apart). An owner's cell is that of the owners
    // before it almost always (a cohort's owners come ring by ring), so a few suffice; a cell asked for again after
    // it was dropped is prepared again. A new cell takes the place of the one asked for longest ago once this many
    // are kept, so a Place's cell stays valid while fewer than this many other cells have been asked for since.
    static constexpr size_t kept_cells = 8;
    // A point in its cell: the cell (null where the point has none), and the point over rho.
    struct Place {
        Cell *cell = nullptr;
        ComplexBall w;
    };
    // The window: the terms within `window_bits` of the largest at some radius of the cell. What is left out is then
    // below 2^-window_bits of the largest term, times the number of terms left out (the envelope's bound counts
    // each at the largest); the tier's own value error is about 2^-100 of the polynomial's majorant, so the default,
    // 104 bits and the bits of the degree, keeps what is left out below it. A test may ask for a narrower window,
    // to see the tier decline where what is left out is too large for a proof.
    FinisherWindows(const std::vector<Coefficient> &coefficients, PiecewiseRootStatistics &statistics,
                    double window_bits = 0)
        : coefficients_(coefficients), statistics_(statistics) {
        degree_ = static_cast<slong>(coefficients.size()) - 1;
        if (degree_ < 1) return;
        ComplexPolynomial enclosed;
        ComplexBall coefficient;
        for (slong j = 0; j <= degree_; ++j) {
            coefficients_[static_cast<size_t>(j)].enclose(coefficient.value(), 64);
            if (!acb_is_finite(coefficient.value())) return;
            acb_poly_set_coeff_acb(enclosed.value(), j, coefficient.value());
        }
        // The leading coefficient's ball may hold 0: no envelope of a known degree.
        if (acb_poly_degree(enclosed.value()) != degree_) return;
        try {
            envelope_.emplace(enclosed.value());
        } catch (const std::exception &) { // a height beyond the envelope's range
            return;
        }
        const auto vertices = envelope_->indices();
        if (vertices.size() < 2 || envelope_->degree() != degree_) {
            envelope_.reset();
            return;
        }
        first_ = vertices.front();
        heights_ = envelope_->negative_heights(degree_);
        for (auto &h : heights_) h = -h;
        window_bits_ = window_bits > 0
                           ? window_bits
                           : 104.0 + static_cast<double>(std::bit_width(static_cast<uint64_t>(degree_)));
    }
    FinisherWindows(const FinisherWindows &) = delete;
    FinisherWindows &operator=(const FinisherWindows &) = delete;
    bool available() const { return envelope_.has_value(); }
    static constexpr double cell_preparation_operations = 0.21;
    static double search_bound(size_t terms) {
        // Each level finds both band ends: each end needs its peak and one
        // bisection. Include the final two ends and the LRU lookup.
        const auto comparisons_per_level = static_cast<size_t>(4 * std::bit_width(terms) + 4);
        return static_cast<double>((static_cast<size_t>(deepest) + 2) * comparisons_per_level + kept_cells);
    }
    // Check one previously paid cell without a hull search, acquisition or
    // eviction. The final proof must still fit its entire disk in the cell.
    Place cached_place(const std::array<int64_t, 3> &key, const acb_t point, slong bits) {
        Place out;
        if (!acb_is_finite(point) || acb_is_zero(point)) return out;
        for (auto &cell : cells_) {
            if (cell.identity() != key || !cell.tier) continue;
            statistics_.work.finisher += 3 * operation_weight(bits);
            acb_div_arb(out.w.value(), point, cell.rho.value(), bits);
            Float lower, upper;
            acb_get_abs_lbound_arf(lower.value(), out.w.value(), 64);
            acb_get_abs_ubound_arf(upper.value(), out.w.value(), 64);
            if (arf_cmp(lower.value(), cell.inner.value()) >= 0 && arf_cmp(upper.value(), cell.outer.value()) <= 0)
                out.cell = &cell;
            break;
        }
        return out;
    }
    // The point's cell, prepared at its first use, and the point over the cell's rho at `bits`. No cell where the
    // point is not finite or is zero, its modulus is beyond the search's range, no piece of the scale is narrow
    // enough for its window, or the tier is unavailable for the window's polynomial.
    Place place(const acb_t point, slong bits, bool retain_failed = false) {
        Place out;
        if (!available() || !acb_is_finite(point) || acb_is_zero(point)) return out;
        Float modulus;
        acb_get_abs_ubound_arf(modulus.value(), point, 64);
        const slong exponent = arf_abs_bound_lt_2exp_si(modulus.value());
        if (exponent < -largest_octave || exponent > largest_octave) return out;
        arf_mul_2exp_si(modulus.value(), modulus.value(), -exponent);
        const double scaled = arf_get_d(modulus.value(), ARF_RND_NEAR); // in [1/2, 1]
        if (!(scaled > 0)) return out;
        Cell *cell = find(static_cast<double>(exponent) + std::log2(scaled), retain_failed);
        if (!cell || !cell->tier) return out;
        out.cell = cell;
        acb_div_arb(out.w.value(), point, cell->rho.value(), bits);
        return out;
    }
    // The tier's rectangle `proved`, of the w plane of `cell`, as a certificate of the source in the z plane; none
    // where the disk the test used may leave the cell, or the rectangle's way back fails its check or the goal
    // (the header's two paragraphs).
    std::optional<Root> published(const Root &proved, const Cell &cell, const cps_options &options, slong bits) const {
        if (!acb_is_finite(proved.box.value())) return std::nullopt;
        ComplexBall used;
        acb_get_mid(used.value(), proved.box.value());
        Magnitude radius;
        mag_max(radius.value(), arb_radref(acb_realref(proved.box.value())), arb_radref(acb_imagref(proved.box.value())));
        mag_mul_2exp_si(radius.value(), radius.value(), 2);
        acb_add_error_mag(used.value(), radius.value());
        Float nearest, farthest;
        acb_get_abs_lbound_arf(nearest.value(), used.value(), 64);
        acb_get_abs_ubound_arf(farthest.value(), used.value(), 64);
        if (arf_cmp(nearest.value(), cell.inner.value()) < 0 || arf_cmp(farthest.value(), cell.outer.value()) > 0)
            return std::nullopt;
        Root out;
        acb_mul_arb(out.box.value(), proved.box.value(), cell.rho.value(), resources::precision_sum(bits, 64));
        if (!acb_is_finite(out.box.value())) return std::nullopt;
        ComplexBall container;
        acb_set(container.value(), out.box.value());
        mag_max(radius.value(), arb_radref(acb_realref(out.box.value())), arb_radref(acb_imagref(out.box.value())));
        mag_mul_2exp_si(radius.value(), radius.value(), -20);
        acb_add_error_mag(container.value(), radius.value());
        out.count = out.multiplicity = 1;
        out.realness = CPS_REAL_UNKNOWN;
        out.publish(bits);
        if (!box_contains(container.value(), out.box.value()) || !meets_goal(out, options, bits)) return std::nullopt;
        out.certificate = "original-coefficient binary64 compensated evaluation of a window of terms, Rouche on two "
                          "circles about the Newton step";
        return out;
    }

  private:
    // The search's limits: moduli between 2^-largest_octave and 2^largest_octave (the cells' ends are binary64
    // numbers octave + first / 2^depth, exact with these limits), and pieces down to 2^-deepest of an octave.
    static constexpr slong largest_octave = slong(1) << 20;
    static constexpr int deepest = 30;
    // A cell is as wide as lets its window's ends stay within this many bits of each other in size across it:
    // (u - l) times the cell's width in octaves. The window of a cell is then about that of one radius at
    // window_bits and these bits more (for a parabola-shaped envelope, sqrt(1 + 128 / window_bits) times as many
    // terms: 1.4), and the cells are few enough for their preparation to stay small beside the passes.
    static constexpr double skew_bits = 128;
    const std::vector<Coefficient> &coefficients_;
    PiecewiseRootStatistics &statistics_;
    std::optional<CoefficientEnvelope> envelope_;
    // The envelope's heights (log2, on the hull) from the first nonzero term on; the terms before it are zero.
    std::vector<double> heights_;
    slong first_ = 0, degree_ = 0;
    double window_bits_ = 0;
    std::list<Cell> cells_; // the one used last first

    double size(slong j, double x) const { return heights_[static_cast<size_t>(j)] + static_cast<double>(j) * x; }
    // The term of largest size at log2 r = x: the sizes are concave in j.
    slong largest(double x) const {
        slong a = first_, b = degree_;
        while (a < b) {
            const slong mid = a + (b - a) / 2;
            if (size(mid + 1, x) > size(mid, x))
                a = mid + 1;
            else
                b = mid;
        }
        return a;
    }
    // The window's ends at log2 r = x: the least and the greatest term within window_bits_ of the largest.
    slong lowest(double x) const {
        const slong top = largest(x);
        const double floor = size(top, x) - window_bits_;
        slong a = first_, b = top;
        while (a < b) {
            const slong mid = a + (b - a) / 2;
            if (size(mid, x) >= floor)
                b = mid;
            else
                a = mid + 1;
        }
        return a;
    }
    slong highest(double x) const {
        const slong top = largest(x);
        const double floor = size(top, x) - window_bits_;
        slong a = top, b = degree_;
        while (a < b) {
            const slong mid = a + (b - a + 1) / 2;
            if (size(mid, x) >= floor)
                a = mid;
            else
                b = mid - 1;
        }
        return a;
    }
    // 2^x at 96 bits, as the exact dyadic number at the middle of its ball.
    static void power_two(arb_t out, double x) {
        RealBall log_two;
        arb_set_d(out, x);
        arb_const_log2(log_two.value(), 96);
        arb_mul(out, out, log_two.value(), 96);
        arb_exp(out, out, 96);
        arb_get_mid_arb(out, out);
    }
    Cell *find(double x, bool retain_failed) {
        // The piece of the scale: an octave, halved toward x until its window is within skew_bits across it.
        const double octave = std::floor(x);
        double low = octave, high = octave + 1;
        int64_t first = 0;
        int depth = 0;
        for (;; ++depth) {
            if (static_cast<double>(highest(high) - lowest(low)) * (high - low) <= skew_bits) break;
            if (depth == deepest) return nullptr;
            const double middle = 0.5 * (low + high);
            first *= 2;
            if (x < middle) {
                high = middle;
            } else {
                low = middle;
                ++first;
            }
        }
        // The cell: that piece, or the piece moved half its width toward x's side where x is in an outer quarter
        // of it, so that a point is never nearer than a quarter of a cell to its cell's ends. (A root on the edge of
        // a piece, as every root of modulus a power of two is on an octave's, would otherwise have no cell that
        // holds the disk its proof used.) The cells are counted in halves of the piece's width from the octave.
        int64_t half = 2 * first;
        const double width = high - low, position = (x - low) / width;
        if (position < 0.25) {
            --half;
            low -= 0.5 * width, high -= 0.5 * width;
        } else if (position >= 0.75) {
            ++half;
            low += 0.5 * width, high += 0.5 * width;
        }
        const slong key = static_cast<slong>(octave);
        for (auto cell = cells_.begin(); cell != cells_.end(); ++cell)
            if (cell->octave == key && cell->depth == depth && cell->half == half) {
                cells_.splice(cells_.begin(), cells_, cell);
                return &cells_.front();
            }
        if (cells_.size() >= kept_cells) {
            if (retain_failed) return nullptr;
            cells_.pop_back();
        }
        cells_.emplace_front();
        Cell &cell = cells_.front();
        cell.octave = key;
        cell.depth = depth;
        cell.half = half;
        cell.lower = lowest(low);
        cell.upper = highest(high);
        prepare(cell, low, high);
        return &cell;
    }
    // The cell's exact numbers and its tier (the header's first paragraph). Timed and charged as the finisher's
    // other preparations are: a ball product a term at the preparation's precision and the tier's own pass, 560 ns
    // a term measured on windows of 50 to 4,500 terms (20 November 2026), 0.21 of the ledger's unit at 159 bits.
    void prepare(Cell &cell, double low, double high) {
        StageTimer timer(statistics_.finisher_preparation_ns);
        const slong bits = machine::double_double_bits + machine::binary64_bits;
        ++statistics_.finisher_window_cells;
        // No term (the binary64 search for the window's ends crossed): nothing to charge, and terms() would wrap.
        if (cell.upper < cell.lower) return;
        statistics_.work.finisher_preparation += cell_preparation_operations * static_cast<double>(cell.terms()) *
                                                 operation_weight(bits);
        if (cell.upper <= cell.lower) return; // one term: no polynomial with a root
        RealBall inner, outer, quotient;
        power_two(inner.value(), low);
        power_two(outer.value(), high);
        const double centre = 0.5 * (low + high), whole = std::floor(centre);
        arb_set_d(cell.rho.value(), std::exp2(centre - whole));
        arb_mul_2exp_si(cell.rho.value(), cell.rho.value(), static_cast<slong>(whole));
        if (!arb_is_positive(inner.value()) || !arb_lt(inner.value(), outer.value()) ||
            !arb_is_positive(cell.rho.value()))
            return;
        arb_div(quotient.value(), inner.value(), cell.rho.value(), 96);
        arb_get_ubound_arf(cell.inner.value(), quotient.value(), 96);
        arb_div(quotient.value(), outer.value(), cell.rho.value(), 96);
        arb_get_lbound_arf(cell.outer.value(), quotient.value(), 96);
        // What the window leaves out, on the cell: the terms below it at the inner radius, those above it at the
        // outer one, each over z^l. The terms before the envelope's first are zero.
        RealBall omitted, part;
        if (cell.lower > first_) {
            envelope_->bound(part.value(), first_, cell.lower - 1, inner.value(), cell.lower, 0);
            arb_add(omitted.value(), omitted.value(), part.value(), 96);
        }
        if (cell.upper < degree_) {
            envelope_->bound(part.value(), cell.upper + 1, degree_, outer.value(), cell.lower, 0);
            arb_add(omitted.value(), omitted.value(), part.value(), 96);
        }
        if (!arb_is_finite(omitted.value())) return;
        Magnitude bound;
        arb_get_mag(bound.value(), omitted.value());
        ComplexPolynomial window;
        RealBall power;
        ComplexBall coefficient;
        arb_one(power.value());
        for (slong k = 0; k <= cell.upper - cell.lower; ++k) {
            coefficients_[static_cast<size_t>(cell.lower + k)].enclose(coefficient.value(), bits);
            acb_mul_arb(coefficient.value(), coefficient.value(), power.value(), bits);
            acb_poly_set_coeff_acb(window.value(), k, coefficient.value());
            arb_mul(power.value(), power.value(), cell.rho.value(), bits);
        }
        const mag_srcptr left_out = mag_is_zero(bound.value()) ? nullptr : bound.value();
        cell.tier.emplace(window.value(), left_out);
        if (!cell.tier->available()) cell.tier.reset();
    }
};

} // namespace certpolysolve::detail
