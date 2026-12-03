#include <certpolysolve/certpolysolve.hpp>
#include "methods/piecewise/root_index.hpp"
#include <cmath>
#include <iostream>
#include <map>
#include <random>

namespace d = certpolysolve::detail;
int main() {
    certpolysolve::ThreadScope lifetime;
    std::mt19937_64 random(0x716273);
    for (slong resolution : {0, 4, 24, 48, FLINT_BITS - 3}) {
        d::RootIndex index(resolution);
        std::vector<d::Root> roots;
        for (unsigned i = 0; i < 300; ++i) {
            d::Root root;
            acb_set_si_si(root.box.value(), static_cast<slong>(random() % 17) - 8,
                          static_cast<slong>(random() % 17) - 8);
            const auto width = -static_cast<slong>(random() % 70);
            arb_add_error_2exp_si(acb_realref(root.box.value()), width);
            arb_add_error_2exp_si(acb_imagref(root.box.value()), width + 1);
            const auto scale = static_cast<slong>(random() % 17) - 8;
            acb_mul_2exp_si(root.box.value(), root.box.value(), scale);
            index.insert(root, roots.size());
            roots.push_back(std::move(root));
        }
        // Include coincident points, axis-crossing wide boxes and widths far
        // below machine relative precision. Compare exact backend geometry,
        // independently of the grid's bins, with and without an ID filter.
        for (const auto &base : roots) {
            for (const slong shift : {0, -1, 1}) {
                d::Root query = base;
                acb_mul_2exp_si(query.box.value(), query.box.value(), shift);
                for (unsigned parity = 0; parity < 3; ++parity) {
                    const auto accept = [&](size_t i) { return parity == 2 || i % 2 == parity; };
                    bool expected = false;
                    for (size_t i = 0; i < roots.size(); ++i)
                        expected |= accept(i) && acb_overlaps(query.box.value(), roots[i].box.value());
                    if (index.overlaps(query, roots, accept) != expected) {
                        std::cerr << "spatial overlap index differs from exhaustive scan\n";
                        return 1;
                    }
                }
            }
        }
    }
    // Queries larger than the boxes kept (a chart's square against the roots inside it): boxes of relative size
    // 2^-30 to 2^-10 scattered over rings, in one index for each resolution as the ownership index keeps them, and
    // queries from a box's own size to the whole plane, some across 0. Every query must find exactly the boxes an
    // exhaustive scan finds, each at least once: the enumeration, not only the first hit.
    {
        std::map<slong, d::RootIndex> levels;
        std::vector<d::Root> boxes;
        std::map<slong, std::vector<size_t>> members;
        std::uniform_real_distribution<double> angle(0, 6.283185307179586), unit(0, 1);
        for (unsigned i = 0; i < 4000; ++i) {
            d::Root root;
            const double modulus = std::ldexp(1 + unit(random), static_cast<int>(random() % 5) - 2), t = angle(random);
            acb_set_d_d(root.box.value(), modulus * std::cos(t), modulus * std::sin(t));
            const slong resolution = 10 + static_cast<slong>(random() % 21);
            arb_add_error_2exp_si(acb_realref(root.box.value()), -resolution);
            arb_add_error_2exp_si(acb_imagref(root.box.value()), -resolution - static_cast<slong>(random() % 2));
            auto [where, inserted] = levels.try_emplace(resolution, resolution);
            (void)inserted;
            where->second.insert(root, boxes.size());
            members[resolution].push_back(boxes.size());
            boxes.push_back(std::move(root));
        }
        size_t queries = 0, found = 0;
        for (unsigned i = 0; i < 1500; ++i) {
            d::Root query;
            if (i % 3 == 0) {
                acb_set(query.box.value(), boxes[random() % boxes.size()].box.value());
            } else {
                const double modulus = std::ldexp(1 + unit(random), static_cast<int>(random() % 7) - 3), t = angle(random);
                acb_set_d_d(query.box.value(), modulus * std::cos(t), modulus * std::sin(t));
            }
            const slong width = -static_cast<slong>(random() % 34) + 3; // 2^3 (across 0) down to 2^-30
            arb_add_error_2exp_si(acb_realref(query.box.value()), width);
            arb_add_error_2exp_si(acb_imagref(query.box.value()), width - static_cast<slong>(random() % 3));
            std::vector<bool> seen(boxes.size(), false), expected(boxes.size(), false);
            for (size_t k = 0; k < boxes.size(); ++k)
                expected[k] = acb_overlaps(query.box.value(), boxes[k].box.value());
            for (const auto &[resolution, index] : levels) {
                index.overlaps(query, boxes, [&](size_t k) {
                    seen[k] = true;
                    return false;
                }, &members[resolution]);
                // The first hit alone, with a filter: as the exhaustive scan of this index's own boxes answers.
                const auto odd = [](size_t k) { return k % 2 == 1; };
                bool any = false;
                for (auto k : members[resolution]) any = any || (expected[k] && odd(k));
                if (index.overlaps(query, boxes, odd, &members[resolution]) != any) {
                    std::cerr << "a larger query's filtered answer differs from the exhaustive scan\n";
                    return 1;
                }
            }
            if (seen != expected) {
                std::cerr << "a larger query does not enumerate exactly the boxes it overlaps\n";
                return 1;
            }
            ++queries;
            for (size_t k = 0; k < boxes.size(); ++k) found += expected[k];
        }
        std::cout << queries << " larger queries enumerate the " << found << " overlaps of an exhaustive scan\n";
    }
    // Degenerate boxes and point queries. A real root's box has imaginary part exactly 0, and the guard and
    // ownership indexes ask about points. Kept: exact points, boxes of zero width or zero height, boxes on the
    // real axis and at 0. Asked: every kept box, its midpoint and its four corners as points (a corner only
    // touches), the point 0, and exact points near the boxes. Every query must enumerate exactly the boxes an
    // exhaustive scan finds.
    {
        size_t asked = 0, found = 0;
        for (slong resolution : {0, 4, 24, 48, FLINT_BITS - 3}) {
            d::RootIndex index(resolution);
            std::vector<d::Root> roots;
            const auto dyadic = [&](arb_t out) { // k 2^e, k in [-8, 8], e in [-12, 3]
                arb_set_si(out, static_cast<slong>(random() % 17) - 8);
                arb_mul_2exp_si(out, out, static_cast<slong>(random() % 16) - 12);
            };
            for (unsigned i = 0; i < 400; ++i) {
                d::Root root;
                dyadic(acb_realref(root.box.value()));
                dyadic(acb_imagref(root.box.value()));
                const slong width = -static_cast<slong>(random() % 40);
                switch (i % 5) {
                case 0: break; // an exact point
                case 1: arb_add_error_2exp_si(acb_realref(root.box.value()), width); break; // zero height
                case 2: arb_add_error_2exp_si(acb_imagref(root.box.value()), width); break; // zero width
                case 3: // on the real axis exactly
                    arb_zero(acb_imagref(root.box.value()));
                    arb_add_error_2exp_si(acb_realref(root.box.value()), width);
                    break;
                default:
                    arb_add_error_2exp_si(acb_realref(root.box.value()), width);
                    arb_add_error_2exp_si(acb_imagref(root.box.value()), width - 1);
                }
                index.insert(root, roots.size());
                roots.push_back(std::move(root));
            }
            const auto ask = [&](const d::Root &query) {
                std::vector<bool> seen(roots.size(), false), expected(roots.size(), false);
                bool any = false;
                for (size_t k = 0; k < roots.size(); ++k) {
                    expected[k] = acb_overlaps(query.box.value(), roots[k].box.value());
                    any = any || expected[k];
                    found += expected[k];
                }
                index.overlaps(query, roots, [&](size_t k) {
                    seen[k] = true;
                    return false;
                });
                ++asked;
                return seen == expected && index.overlaps(query, roots, [](size_t) { return true; }) == any;
            };
            d::Root query;
            bool same = ask(query); // the point 0
            for (size_t k = 0; k < roots.size() && same; ++k) {
                same = ask(roots[k]);
                d::Float left, right, bottom, top;
                arb_get_interval_arf(left.value(), right.value(), acb_realref(roots[k].box.value()), ARF_PREC_EXACT);
                arb_get_interval_arf(bottom.value(), top.value(), acb_imagref(roots[k].box.value()), ARF_PREC_EXACT);
                acb_get_mid(query.box.value(), roots[k].box.value());
                same = same && ask(query);
                for (const auto *x : {&left, &right})
                    for (const auto *y : {&bottom, &top}) {
                        arb_set_arf(acb_realref(query.box.value()), x->value());
                        arb_set_arf(acb_imagref(query.box.value()), y->value());
                        same = same && ask(query);
                    }
                dyadic(acb_realref(query.box.value()));
                dyadic(acb_imagref(query.box.value()));
                same = same && ask(query);
            }
            if (!same) {
                std::cerr << "a point query or a degenerate box differs from the exhaustive scan\n";
                return 1;
            }
        }
        std::cout << asked << " queries on points and degenerate boxes enumerate the " << found
                  << " overlaps of an exhaustive scan\n";
    }
    // The levels a larger query must read, at their two ends. Kept: small boxes centred on the circles of radius
    // 2^m (they lie across a power of two, one level above the boxes just inside it) and just inside them. Asked:
    // sectors that reach from a tenth of 2^m to just below it or just above it, and from just above 2^(m-1)
    // outward, in each direction. The top level is one above the query's own; the bottom one is its own.
    {
        size_t asked = 0, found = 0;
        for (slong resolution : {8, 24, 48}) {
            d::RootIndex index(resolution);
            std::vector<d::Root> roots;
            for (slong m = -3; m <= 3; ++m)
                for (unsigned direction = 0; direction < 8; ++direction)
                    for (unsigned place = 0; place < 3; ++place) { // on the circle, just inside it, at three quarters
                        d::Root root;
                        const double modulus = std::ldexp(place == 0 ? 1.0 : place == 1 ? 1 - 0x1p-9 : 0.75, static_cast<int>(m));
                        const double t = 0.7853981633974483 * direction;
                        acb_set_d_d(root.box.value(), modulus * std::cos(t), modulus * std::sin(t));
                        arb_add_error_2exp_si(acb_realref(root.box.value()), m - 10);
                        arb_add_error_2exp_si(acb_imagref(root.box.value()), m - 10);
                        index.insert(root, roots.size());
                        roots.push_back(std::move(root));
                    }
            for (slong m = -3; m <= 3; ++m)
                for (unsigned direction = 0; direction < 8; ++direction)
                    for (unsigned kind = 0; kind < 4; ++kind) {
                        // A thin rectangle along the direction, between two moduli.
                        const double inner = std::ldexp(kind == 3 ? 0.5 + 0x1p-11 : 0.1, static_cast<int>(m));
                        const double outer = std::ldexp(kind == 0 ? 1 - 0x1p-12 : kind == 1 ? 1 + 0x1p-12 : kind == 2 ? 1 - 0x1p-8 : 6.0,
                                                        static_cast<int>(m));
                        const double t = 0.7853981633974483 * direction, c = std::cos(t), sn = std::sin(t);
                        d::Root query;
                        d::RealBall low, high;
                        arb_set_d(low.value(), std::min(inner * c, outer * c));
                        arb_set_d(high.value(), std::max(inner * c, outer * c));
                        arb_union(acb_realref(query.box.value()), low.value(), high.value(), 128);
                        arb_set_d(low.value(), std::min(inner * sn, outer * sn));
                        arb_set_d(high.value(), std::max(inner * sn, outer * sn));
                        arb_union(acb_imagref(query.box.value()), low.value(), high.value(), 128);
                        std::vector<bool> seen(roots.size(), false), expected(roots.size(), false);
                        for (size_t k = 0; k < roots.size(); ++k) {
                            expected[k] = acb_overlaps(query.box.value(), roots[k].box.value());
                            found += expected[k];
                        }
                        index.overlaps(query, roots, [&](size_t k) {
                            seen[k] = true;
                            return false;
                        });
                        ++asked;
                        if (seen != expected) {
                            std::cerr << "a query ending beside a power of two misses a box of the level above or below\n";
                            return 1;
                        }
                    }
        }
        std::cout << asked << " queries ending beside a power of two enumerate the " << found
                  << " overlaps of an exhaustive scan\n";
    }
    // Compact exponents near the backend index boundary must use exhaustive
    // geometry without overflowing the neighbor-bin loop or expanding them.
    d::RootIndex extreme;
    std::vector<d::Root> huge;
    for (slong exponent : {WORD_MIN + 1, WORD_MIN + 2, WORD_MAX - 2, WORD_MAX - 1}) {
        d::Root root;
        acb_one(root.box.value());
        acb_mul_2exp_si(root.box.value(), root.box.value(), exponent);
        extreme.insert(root, huge.size());
        huge.push_back(std::move(root));
    }
    for (size_t i = 0; i < huge.size(); ++i)
        if (!extreme.overlaps(huge[i], huge, [i](size_t j) { return i == j; })) {
            std::cerr << "extreme exponent fallback lost an overlap\n";
            return 1;
        }
    std::cout << "13500 filtered overlap queries and compact exponent boundaries match exhaustive geometry\n";
}
