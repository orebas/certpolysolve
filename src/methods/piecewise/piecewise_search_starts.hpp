#pragma once
// Where the search for missing roots (seed_missing_roots, piecewise_rounds.cpp) starts its free points under
// PiecewiseRootConfig::search_polygon_starts: on the circles of the input's Newton polygon, as many on each as roots
// are missing there, in place of one circle at twice Fujiwara's bound. A guide only: where a point starts decides
// nothing that is proved (the seeds are polished and certified as any other candidate).
//
// Why (the cluster study, probe 1, 23 November 2026): that circle lies outside every root, as far out as the largest
// root's bound; with roots on many scales (three of modulus 2^42 to 2^48 beside 766 near 1 on a resultant of degree
// 769) the points start at 10^15 and every sweep the search can afford is spent coming in, and on planted inputs of
// degree 16,384 a third to all of a run's evaluations are that approach from radius 14 to 16. The polygon's circles
// are the classical starting radii of Aberth's iteration (Bini, Numer. Algorithms 13, 1996): the moduli of the roots
// lie within a factor of the degree of them, counted by the edges' lengths.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace certpolysolve::detail {
struct PolygonCircle {
    // An edge of the upper hull of (k, log2 |a_k|) from k = j1 to j2: its tropical root, log2 radius
    // (log2 |a_j1| - log2 |a_j2|) / (j2 - j1), and the j2 - j1 roots the polygon puts about it.
    double log2_radius = 0;
    size_t multiplicity = 0;
};

// The circles of the upper hull of the points (k, log2_magnitude[k]) whose value is finite (a zero coefficient is
// -infinity and is left out), in increasing radius; empty where fewer than two are finite.
inline std::vector<PolygonCircle> newton_polygon_circles(const std::vector<double> &log2_magnitude) {
    std::vector<std::pair<double, double>> hull;
    for (size_t k = 0; k < log2_magnitude.size(); ++k) {
        const double y = log2_magnitude[k];
        if (!std::isfinite(y)) continue;
        const double x = static_cast<double>(k);
        // Keep the hull concave from above: drop the last point while it lies on or below the chord to (x, y).
        while (hull.size() >= 2) {
            const auto &[x1, y1] = hull[hull.size() - 2];
            const auto &[x2, y2] = hull.back();
            if ((y2 - y1) * (x - x1) <= (y - y1) * (x2 - x1)) hull.pop_back();
            else break;
        }
        hull.emplace_back(x, y);
    }
    std::vector<PolygonCircle> circles;
    for (size_t e = 0; e + 1 < hull.size(); ++e) {
        const double run = hull[e + 1].first - hull[e].first;
        circles.push_back({(hull[e].second - hull[e + 1].second) / run, static_cast<size_t>(run)});
    }
    return circles;  // the hull's slopes fall from left to right, so the radii rise
}

// The circle nearest to a modulus in log2 radius (circles in increasing radius, at least one), a tie to the smaller
// radius. The radii rise strictly (the hull drops collinear points), so it is one of the two about the modulus, found
// by bisection: a polygon of n edges (log |c_k| concave, as for 1/k!) costs log n a held root, not n.
inline size_t nearest_polygon_circle(const std::vector<PolygonCircle> &circles, double log2_modulus) {
    const auto above = std::lower_bound(circles.begin(), circles.end(), log2_modulus,
                                        [](const PolygonCircle &c, double x) { return c.log2_radius < x; });
    const size_t i = static_cast<size_t>(above - circles.begin());
    if (i == circles.size()) return circles.size() - 1;
    if (i > 0 && log2_modulus - circles[i - 1].log2_radius <= circles[i].log2_radius - log2_modulus) return i - 1;
    return i;
}

// How many of `missing` free points start on each circle. Each held root, given as (log2 of its modulus, its
// count), goes to the circle nearest in log2 radius; a circle's deficit is its multiplicity less what it holds, at
// least zero. The points are shared in proportion to the deficits by the largest remainders (a tie to the earlier
// circle), or in proportion to the multiplicities where every deficit is zero. The counts sum to `missing`.
inline std::vector<size_t> polygon_start_counts(const std::vector<PolygonCircle> &circles,
                                                const std::vector<std::pair<double, double>> &held, size_t missing) {
    std::vector<size_t> counts(circles.size(), 0);
    if (circles.empty() || missing == 0) return counts;
    std::vector<double> holds(circles.size(), 0);
    for (const auto &[log2_modulus, weight] : held)
        if (std::isfinite(log2_modulus)) holds[nearest_polygon_circle(circles, log2_modulus)] += weight;
    std::vector<double> share(circles.size());
    double total = 0;
    for (size_t c = 0; c < circles.size(); ++c) {
        share[c] = std::max(0.0, static_cast<double>(circles[c].multiplicity) - holds[c]);
        total += share[c];
    }
    if (!(total > 0)) {
        total = 0;
        for (size_t c = 0; c < circles.size(); ++c) total += share[c] = static_cast<double>(circles[c].multiplicity);
    }
    size_t given = 0;
    std::vector<std::pair<double, size_t>> remainders;
    for (size_t c = 0; c < circles.size(); ++c) {
        const double exact = static_cast<double>(missing) * share[c] / total;
        counts[c] = static_cast<size_t>(std::floor(exact));
        given += counts[c];
        remainders.emplace_back(exact - std::floor(exact), c);
    }
    std::stable_sort(remainders.begin(), remainders.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    for (size_t k = 0; given < missing; ++k, ++given) ++counts[remainders[k % remainders.size()].second];
    return counts;
}
} // namespace certpolysolve::detail
