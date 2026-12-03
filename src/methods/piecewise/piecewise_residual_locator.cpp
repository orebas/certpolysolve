#include "methods/piecewise/piecewise_residual_source.hpp"
#include "core/cover.hpp"
#include "core/heuristics.hpp"
#include "core/query.hpp"
#include "core/resource_limits.hpp"
#include "input/coefficients/polynomial_input.hpp"
#include "numeric/candidates/machine_candidates.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>

namespace certpolysolve::detail {
namespace {
using Point = std::complex<double>;
using Points = std::vector<Point>;
using Balls = std::vector<ComplexBall>;

// The locator hands tentative points to original-source certification. Its
// range, separation and precision refusals leave the ordinary call available.
struct Refused {};
void poll(const cps_options &options) {
    if (options.cancelled())
        throw Refused{};
}
ComplexBall exact_point(Point p) {
    ComplexBall result;
    acb_set_d_d(result.value(), p.real(), p.imag());
    return result;
}
Point midpoint(acb_srcptr coefficient) {
    return {arf_get_d(arb_midref(acb_realref(coefficient)), ARF_RND_NEAR),
            arf_get_d(arb_midref(acb_imagref(coefficient)), ARF_RND_NEAR)};
}
bool finite(Point p) { return std::isfinite(p.real()) && std::isfinite(p.imag()); }

// Subtract the held midpoint powers from the Newton sums of the whole
// polynomial. Newton's identities then recover a monic degree-k proposal.
ComplexPolynomial moment_polynomial(const DensePolynomial &p, std::span<const Root> held, size_t k,
                                   slong bits, const cps_options &options, PiecewiseResidualSourceWork &work) {
    poll(options);
    const size_t n = p.coefficients.size()-1;
    Balls top(k+1), sums(k+1), coefficients(k+1);
    ComplexBall leading, power;
    p.coefficients[n].enclose(leading.value(), bits);
    if (acb_contains_zero(leading.value()))
        throw Refused{};
    for (size_t j = 1; j <= k; ++j) {
        p.coefficients[n-j].enclose(top[j].value(), bits);
        acb_div(top[j].value(), top[j].value(), leading.value(), bits);
        acb_mul_ui(sums[j].value(), top[j].value(), j, bits);
        for (size_t h = 1; h < j; ++h)
            acb_addmul(sums[j].value(), top[h].value(), sums[j-h].value(), bits);
        acb_neg(sums[j].value(), sums[j].value());
    }
    for (const auto &root : held) {
        for (uint64_t copy = 0; copy < root.count; ++copy) {
            poll(options);
            work.owner_visits += k;
            ComplexBall center;
            acb_get_mid(center.value(), root.box.value());
            acb_set(power.value(), center.value());
            for (size_t j = 1; j <= k; ++j) {
                acb_sub(sums[j].value(), sums[j].value(), power.value(), bits);
                if (j < k)
                    acb_mul(power.value(), power.value(), center.value(), bits);
            }
        }
    }
    ComplexPolynomial result;
    acb_one(coefficients[0].value());
    acb_poly_set_coeff_acb(result.value(), static_cast<slong>(k), coefficients[0].value());
    for (size_t j = 1; j <= k; ++j) {
        for (size_t h = 1; h <= j; ++h)
            acb_submul(coefficients[j].value(), coefficients[j-h].value(), sums[h].value(), bits);
        acb_div_ui(coefficients[j].value(), coefficients[j].value(), j, bits);
        acb_get_mid(power.value(), coefficients[j].value());
        acb_poly_set_coeff_acb(result.value(), static_cast<slong>(k-j), power.value());
    }
    return result;
}

Points solve_small(const ComplexPolynomial &poly, Point origin, slong bits, const cps_options &options,
                   PiecewiseResidualSourceWork &work) {
    const slong k = acb_poly_degree(poly.value());
    if (k < 1)
        throw Refused{};
    Points out;
    if (k <= 2) {
        ComplexBall a, b, disc;
        acb_poly_get_coeff_acb(b.value(), poly.value(), k-1);
        acb_neg(b.value(), b.value());
        if (k == 1) {
            out.push_back(midpoint(b.value()) + origin);
        } else {
            acb_mul(disc.value(), b.value(), b.value(), bits);
            acb_poly_get_coeff_acb(a.value(), poly.value(), 0);
            acb_mul_2exp_si(a.value(), a.value(), 2);
            acb_sub(disc.value(), disc.value(), a.value(), bits);
            acb_get_mid(disc.value(), disc.value());
            acb_sqrt(disc.value(), disc.value(), bits);
            for (int sign : {1, -1}) {
                if (sign == 1)
                    acb_add(a.value(), b.value(), disc.value(), bits);
                else
                    acb_sub(a.value(), b.value(), disc.value(), bits);
                acb_mul_2exp_si(a.value(), a.value(), -1);
                out.push_back(midpoint(a.value()) + origin);
            }
        }
    } else {
        poll(options);
        ComplexPolynomial midpoly;
        ComplexBall mid;
        for (slong j = 0; j <= k; ++j) {
            acb_get_mid(mid.value(), poly.value()->coeffs+j);
            if (!acb_is_finite(mid.value()))
                throw Refused{};
            acb_poly_set_coeff_acb(midpoly.value(), j, mid.value());
        }
        RootVector seeds(k);
        if (!initial_candidates(seeds.data(), midpoly.value(), bits))
            throw Refused{};
        auto engine = prepare_machine_engine(IterationMethod::Aberth, ArithmeticTier::Binary64,
                                             midpoly.value(), seeds.view());
        if (!engine)
            throw Refused{};
        CandidateStatistics stats{};
        for (uint64_t j = 0; j < heuristics::initial_sweep_allowance; ++j) {
            poll(options);
            auto state = engine->advance(1, options, stats);
            ++work.small_sweeps;
            if (state.candidates.cancelled)
                throw Refused{};
            if (state.arithmetic_failure || state.exhausted || !state.active || state.candidates.converged)
                break;
        }
        engine->export_candidates(seeds.data());
        for (slong j = 0; j < k; ++j)
            out.push_back(midpoint(seeds[j]) + origin);
    }
    if (!std::all_of(out.begin(), out.end(), finite))
        throw Refused{};
    std::stable_sort(out.begin(), out.end(), [](Point a, Point b) {
        return a.real() != b.real() ? a.real() < b.real() : a.imag() < b.imag();
    });
    return out;
}

// Evaluate the original coefficient row by pairing adjacent terms before
// squaring the argument. The grouping is also used for the held product.
ComplexBall balanced_value(Balls &row, const ComplexBall &z, slong bits) {
    auto power = z;
    size_t n = row.size();
    while (n > 1) {
        for (size_t j = 0; j < n/2; ++j) {
            if (j)
                acb_set(row[j].value(), row[2*j].value());
            acb_addmul(row[j].value(), power.value(), row[2*j+1].value(), bits);
        }
        if (n % 2)
            acb_set(row[n/2].value(), row[n-1].value());
        n = (n+1)/2;
        if (n > 1)
            acb_sqr(power.value(), power.value(), bits);
    }
    return row.front();
}

Balls sample_weights(const DensePolynomial &p, std::span<const Root> held, const Points &nodes, slong bits,
                     const cps_options &options, PiecewiseResidualSourceWork &work) {
    poll(options);
    const size_t n = p.coefficients.size();
    Balls coefficients(n), row(n), weights(nodes.size());
    for (size_t j = 0; j < n; ++j)
        p.coefficients[j].enclose(coefficients[j].value(), bits);
    for (size_t i = 0; i < nodes.size(); ++i) {
        poll(options);
        const auto z = exact_point(nodes[i]);
        size_t count = 0;
        for (const auto &root : held) {
            for (uint64_t copy = 0; copy < root.count; ++copy)
                acb_sub(row[count++].value(), z.value(), root.box.value(), bits);
        }
        work.owner_visits += count;
        auto denominator = piecewise_residual_detail::product(std::span(row).first(count), bits);
        acb_mul(denominator.value(), denominator.value(), coefficients.back().value(), bits);
        ComplexBall difference;
        for (size_t j = 0; j < nodes.size(); ++j) {
            if (j != i) {
                auto other = exact_point(nodes[j]);
                acb_sub(difference.value(), z.value(), other.value(), bits);
                acb_mul(denominator.value(), denominator.value(), difference.value(), bits);
            }
        }
        if (acb_contains_zero(denominator.value()))
            throw Refused{};
        row = coefficients;
        const auto value = balanced_value(row, z, bits);
        ++work.source_values;
        acb_div(weights[i].value(), value.value(), denominator.value(), bits);
        if (!acb_is_finite(weights[i].value()))
            throw Refused{};
    }
    return weights;
}

Point correction_center(const Points &nodes, const Balls &weights) {
    const size_t k = nodes.size();
    std::vector<size_t> group(k);
    std::iota(group.begin(), group.end(), 0);
    std::vector<double> radii;
    for (const auto &weight : weights) {
        Magnitude size;
        acb_get_mag(size.value(), weight.value());
        radii.push_back(static_cast<double>(k) * mag_get_d(size.value()));
    }
    for (size_t i = 0; i < k; ++i)
        for (size_t j = 0; j < i; ++j)
            if (group[i] != group[j] && std::abs(nodes[i]-nodes[j]) <= radii[i]+radii[j]) {
                // Preserve the first group's label, including ties in size.
                const auto kept = group[i], removed = group[j];
                std::replace(group.begin(), group.end(), removed, kept);
            }
    std::vector<size_t> count(k);
    Points sum(k);
    for (size_t i = 0; i < k; ++i) {
        ++count[group[i]];
        sum[group[i]] += nodes[i];
    }
    const auto largest = static_cast<size_t>(std::max_element(count.begin(), count.end())-count.begin());
    return sum[largest] / static_cast<double>(count[largest]);
}

// Write the interpolant in coordinates z=center+w. L accumulates the pole
// product and S its weighted partial products, without dividing by z-t_i.
ComplexPolynomial interpolate(Point center, const Points &nodes, const Balls &weights, slong bits) {
    ComplexPolynomial product, sum, factor, term;
    acb_poly_one(product.value());
    acb_poly_set_coeff_si(factor.value(), 1, 1);
    for (size_t j = 0; j < nodes.size(); ++j) {
        auto delta = exact_point(center);
        const auto node = exact_point(nodes[j]);
        acb_sub(delta.value(), delta.value(), node.value(), bits);
        acb_poly_set_coeff_acb(factor.value(), 0, delta.value());
        acb_poly_scalar_mul(term.value(), product.value(), weights[j].value(), bits);
        acb_poly_mul(sum.value(), sum.value(), factor.value(), bits);
        acb_poly_add(sum.value(), sum.value(), term.value(), bits);
        acb_poly_mul(product.value(), product.value(), factor.value(), bits);
    }
    acb_poly_add(sum.value(), sum.value(), product.value(), bits);
    return sum;
}
} // namespace

std::vector<ComplexBall> piecewise_residual_starts(const DensePolynomial &p, std::span<const Root> held,
    uint64_t missing, slong bits, const cps_options &options, PiecewiseResidualSourceWork &work) {
    // Proposals only: any goal and precision the finisher admits. Until 29 November 2026 this repeated the first
    // admission rule (53 bits, counted goal, no temporary-memory limit), so the broader finisher found no start
    // at any other goal. The sampling rows hold one ball a held copy and node; they must fit the caller's limit.
    const uint64_t row_bytes = resources::multiply(resources::multiply(p.coefficients.size(), missing + 1),
                                                   static_cast<uint64_t>(sizeof(acb_struct)));
    if (!missing || missing > 64 || p.coefficients.empty() || missing >= p.coefficients.size()-1 ||
        options.real_only || bits < 64 || options.max_work_bits < 64 || options.cancelled() ||
        !resources::storage_fits(row_bytes, options.temporary_bytes))
        return {};
    bits = static_cast<slong>(std::min<uint64_t>(static_cast<uint64_t>(bits), options.max_work_bits));
    if (!piecewise_residual_owners_meet_goal(held, p.coefficients.size()-1-missing, bits, options))
        return {};
    const auto k = static_cast<size_t>(missing);
    try {
        poll(options);
        if (!std::all_of(p.coefficients.begin(), p.coefficients.end(), [](const auto &v) { return v.exact(); }))
            return {};
        auto rough = moment_polynomial(p, held, k, bits, options, work);
        ComplexBall centroid;
        acb_div_si(centroid.value(), rough.value()->coeffs+k-1, -static_cast<slong>(k), bits);
        const Point origin = midpoint(centroid.value());
        if (!finite(origin))
            return {};
        const auto center = exact_point(origin);
        poll(options);
        acb_poly_taylor_shift(rough.value(), rough.value(), center.value(), bits);
        const auto nodes = solve_small(rough, origin, bits, options, work);
        const auto weights = sample_weights(p, held, nodes, bits, options, work);
        poll(options);
        const Point corrected_center = correction_center(nodes, weights);
        poll(options);
        const auto local = interpolate(corrected_center, nodes, weights, bits);
        const auto corrected = solve_small(local, corrected_center, bits, options, work);
        if (corrected.size() != k)
            return {};
        Balls result;
        result.reserve(k);
        for (Point z : corrected) {
            result.push_back(exact_point(z));
            if (result.size() < k && options.cancelled())
                break;
        }
        // At admission, poll even if the transfer stopped between nodes.
        if (options.cancelled() || result.size() != k)
            return {};
        return result;
    } catch (const Refused &) {
        return {};
    }
}
} // namespace certpolysolve::detail
