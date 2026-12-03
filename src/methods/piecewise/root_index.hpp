#pragma once
#include <functional>
#include "core/cover.hpp"
#include "core/wide_int.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <compare>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <vector>

namespace certpolysolve::detail {
// An exponent-normalized grid indexes complete rectangle bounds, not only
// centers. Narrow nonzero boxes can overlap only in neighboring exponent bins.
// Wide boxes use a conservative fallback; the scaling contract uses >=53 bits.
//
// A box that lies within a factor of two in modulus, below 2^e, is kept at level e in the cells of the grid of step
// 2^(e - resolution) that its two intervals meet, when they are at most three a side; every other box is kept in a
// list that every query reads (wide_). A query finds the boxes it overlaps among those of the cells its own intervals
// meet at each level a box overlapping it can have. Where that is at most three cells a side at the levels e - 1 to
// e + 1 (a query no larger than the boxes kept) the cells are looked up one by one. A larger query (a chart's square
// against the roots proved inside it, a guard against the finer proofs inside it) reads the occupied cells of the
// aligned square blocks that cover its range: the cells are ordered by level and then by their two coordinates
// interleaved bit by bit (Morton's order), in which the cells of an aligned block of side 2^j are consecutive, and at
// most four such blocks with 2^j above the range's longer side cover it. So a query costs the occupied cells of at
// most sixteen times its own range and the list of wide boxes, not every box of the index: until 20 November 2026 a
// larger query read them all, a cost of the number of boxes for each. That bound is what the change is for. No time
// was gained where it was measured: a random polynomial of degree 65,536 makes about 400 such queries in a solve,
// which takes 115 s either way with every counter the same. Which boxes a query finds is unchanged: exactly those
// that overlap it (tests/test_root_index.cpp compares with an exhaustive scan).
class RootIndex {
    struct Key {
        slong level;
        uint64_t high, low; // the two coordinates' upper and lower halves, interleaved
        auto operator<=>(const Key &) const = default;
    };
    std::map<Key, std::vector<size_t>> cells_;
    std::vector<size_t> wide_;
    slong resolution_;
    // A signed coordinate as an unsigned one in the same order.
    static uint64_t biased(slong x) { return static_cast<uint64_t>(x) ^ (uint64_t{1} << 63); }
    // The 32 bits of x at the even positions of 64.
    static uint64_t spread(uint64_t x) {
        x &= 0xffffffffu;
        x = (x | (x << 16)) & 0x0000ffff0000ffffu;
        x = (x | (x << 8)) & 0x00ff00ff00ff00ffu;
        x = (x | (x << 4)) & 0x0f0f0f0f0f0f0f0fu;
        x = (x | (x << 2)) & 0x3333333333333333u;
        x = (x | (x << 1)) & 0x5555555555555555u;
        return x;
    }
    // spread's inverse: the bits at the even positions of x.
    static uint64_t gathered(uint64_t x) {
        x &= 0x5555555555555555u;
        x = (x | (x >> 1)) & 0x3333333333333333u;
        x = (x | (x >> 2)) & 0x0f0f0f0f0f0f0f0fu;
        x = (x | (x >> 4)) & 0x00ff00ff00ff00ffu;
        x = (x | (x >> 8)) & 0x0000ffff0000ffffu;
        x = (x | (x >> 16)) & 0x00000000ffffffffu;
        return x;
    }
    static Key key(slong level, uint64_t ux, uint64_t uy) {
        return {level, (spread(ux >> 32) << 1) | spread(uy >> 32), (spread(ux) << 1) | spread(uy)};
    }
    static Key key(slong level, slong x, slong y) { return key(level, biased(x), biased(y)); }
    static uint64_t x_of(const Key &k) { return (gathered(k.high >> 1) << 32) | gathered(k.low >> 1); }
    static uint64_t y_of(const Key &k) { return (gathered(k.high) << 32) | gathered(k.low); }
    // floor(x 2^scale) where a slong holds it with a bit to spare (arf_get_si stops the program otherwise): for
    // |x| < 2^m, where m + scale <= FLINT_BITS - 2, the sum taken without overflow.
    static bool floor_scaled(slong &out, const arf_t x, slong scale) {
        if (!arf_is_finite(x)) return false;
        if (arf_is_zero(x)) { out = 0; return true; }
        const slong m = arf_abs_bound_lt_2exp_si(x), limit = FLINT_BITS - 2;
        if (scale > 0 ? m > limit - scale : (m > limit && scale > limit - m)) return false;
        Float scaled;
        arf_mul_2exp_si(scaled.value(), x, scale);
        out = arf_get_si(scaled.value(), ARF_RND_FLOOR);
        return true;
    }
    bool grid(const Root &r, slong exponent, std::array<slong, 4> &bounds, bool *representable = nullptr) const {
        if (representable) *representable = false;
        slong scale;
        if (subtract_overflows(resolution_, exponent, &scale)) return false;
        Float lo, hi;
        for (int axis = 0; axis < 2; ++axis) {
            arb_get_interval_arf(lo.value(), hi.value(),
                                 axis ? acb_imagref(r.box.value()) : acb_realref(r.box.value()), 64);
            arf_mul_2exp_si(lo.value(), lo.value(), scale);
            arf_mul_2exp_si(hi.value(), hi.value(), scale);
            bounds[static_cast<size_t>(2 * axis)] = arf_get_si(lo.value(), ARF_RND_FLOOR);
            bounds[static_cast<size_t>(2 * axis + 1)] = arf_get_si(hi.value(), ARF_RND_FLOOR);
        }
        if (representable) *representable = true;
        return bounds[1] - bounds[0] <= 2 && bounds[3] - bounds[2] <= 2;
    }
    // The cells a box of any size meets at level `exponent`; false where a slong cannot hold them.
    bool range(const Root &r, slong exponent, std::array<slong, 4> &bounds) const {
        slong scale;
        if (subtract_overflows(resolution_, exponent, &scale)) return false;
        Float lo, hi;
        for (int axis = 0; axis < 2; ++axis) {
            arb_get_interval_arf(lo.value(), hi.value(),
                                 axis ? acb_imagref(r.box.value()) : acb_realref(r.box.value()), 64);
            if (!floor_scaled(bounds[static_cast<size_t>(2 * axis)], lo.value(), scale) ||
                !floor_scaled(bounds[static_cast<size_t>(2 * axis + 1)], hi.value(), scale))
                return false;
        }
        return true;
    }
    static bool bin(const Root &r, slong &exponent) {
        Float lo, hi;
        acb_get_abs_lbound_arf(lo.value(), r.box.value(), 64);
        acb_get_abs_ubound_arf(hi.value(), r.box.value(), 64);
        if (!arf_is_finite(hi.value()) || arf_sgn(lo.value()) <= 0)
            return false;
        exponent = arf_abs_bound_lt_2exp_si(hi.value());
        // The neighbor loop visits e-1 through e+1 and then increments once.
        if (exponent <= WORD_MIN + 1 || exponent >= WORD_MAX - 1) return false;
        arf_mul_2exp_si(hi.value(), hi.value(), -1);
        return arf_cmp(lo.value(), hi.value()) > 0;
    }
    // floor(floor(x)/2) = floor(x/2), including negative coordinates.
    static std::array<slong, 4> coarsen(std::array<slong, 4> bounds) {
        for (auto &x : bounds) x = x / 2 - (x < 0 && x % 2 != 0);
        return bounds;
    }
    // `visit` on the boxes of the occupied cells of `level` within `bounds` (of every cell of the level without
    // bounds), until it returns true; a box may come more than once, and boxes of cells just outside may come too.
    template <class Visit> bool cells_in(slong level, const std::array<slong, 4> *bounds, const Visit &visit) const {
        const auto run = [&](const Key &first, const Key &last, const std::array<uint64_t, 4> *inside) {
            for (auto cell = cells_.lower_bound(first); cell != cells_.end() && cell->first <= last; ++cell) {
                if (inside) {
                    const uint64_t x = x_of(cell->first), y = y_of(cell->first);
                    if (x < (*inside)[0] || x > (*inside)[1] || y < (*inside)[2] || y > (*inside)[3]) continue;
                }
                for (auto i : cell->second)
                    if (visit(i)) return true;
            }
            return false;
        };
        const uint64_t all = ~uint64_t{0};
        if (!bounds) return run(key(level, uint64_t{0}, uint64_t{0}), key(level, all, all), nullptr);
        const std::array<uint64_t, 4> u{biased((*bounds)[0]), biased((*bounds)[1]), biased((*bounds)[2]),
                                        biased((*bounds)[3])};
        // Blocks of side 2^j, j the least with 2^j above the longer side less one: each coordinate's range then
        // meets at most two of them.
        const int j = std::bit_width(std::max(u[1] - u[0], u[3] - u[2]));
        if (j >= 63) return run(key(level, uint64_t{0}, uint64_t{0}), key(level, all, all), &u);
        const uint64_t mask = (uint64_t{1} << j) - 1;
        for (uint64_t bx = u[0] >> j;; ++bx) {
            for (uint64_t by = u[2] >> j;; ++by) {
                if (run(key(level, bx << j, by << j), key(level, (bx << j) | mask, (by << j) | mask), &u))
                    return true;
                if (by == u[3] >> j) break;
            }
            if (bx == u[1] >> j) break;
        }
        return false;
    }

  public:
    explicit RootIndex(slong resolution = 24) : resolution_(resolution) {
        if (resolution < 0 || resolution > FLINT_BITS - 3)
            throw std::invalid_argument("spatial index resolution exceeds signed grid coordinates");
    }
    bool overlaps(const Root &r, const std::vector<Root> &roots,
                  const std::function<bool(size_t)> &accept = {},
                  const std::vector<size_t> *members = nullptr) const {
        auto hit = [&](size_t i) {
            return acb_overlaps(r.box.value(), roots[i].box.value()) && (!accept || accept(i));
        };
        auto scan = [&] {
            if (members) {
                for (auto i : *members) if (hit(i)) return true;
            } else {
                for (size_t i = 0; i < roots.size(); ++i) if (hit(i)) return true;
            }
            return false;
        };
        // A query that is not within a factor of two in modulus, or is larger than three cells a side: the boxes of
        // the cells its intervals meet at every level a box overlapping it can have. Such a box, kept at level e,
        // has its moduli in (2^(e-2), 2^e) and a point in common with the query, whose moduli lie in [lo, hi] with
        // 2^(a-1) <= lo < 2^a and hi < 2^b: so 2^e > lo gives e >= a, and 2^(e-2) < hi gives e <= b + 1. (The scan
        // remains for a query that is not finite, or with exponents at the ends of a slong.)
        auto larger = [&] {
            Float lo, hi;
            acb_get_abs_lbound_arf(lo.value(), r.box.value(), 64);
            acb_get_abs_ubound_arf(hi.value(), r.box.value(), 64);
            if (!arf_is_finite(hi.value()) || !acb_is_finite(r.box.value())) return scan();
            if (arf_is_zero(hi.value())) { // the point 0: only a box that holds 0 overlaps it, and none is in a cell
                for (auto i : wide_) if (hit(i)) return true;
                return false;
            }
            const slong last = arf_abs_bound_lt_2exp_si(hi.value());
            const bool from_zero = arf_sgn(lo.value()) <= 0;
            const slong first = from_zero ? WORD_MIN : arf_abs_bound_lt_2exp_si(lo.value());
            if (last >= WORD_MAX - 1 || last <= WORD_MIN + 1 || (!from_zero && first <= WORD_MIN + 1)) return scan();
            for (auto i : wide_) if (hit(i)) return true;
            std::array<slong, 4> bounds{};
            bool known = false;
            slong known_level = 0;
            for (auto cell = cells_.lower_bound(Key{first, 0, 0}); cell != cells_.end() && cell->first.level <= last + 1;
                 cell = cells_.lower_bound(Key{cell->first.level + 1, 0, 0})) {
                const slong level = cell->first.level;
                // The range at this level: the one of the level below coarsened, or computed.
                slong above;
                if (known && !subtract_overflows(level, known_level, &above) && above < FLINT_BITS) {
                    for (; known_level < level; ++known_level) bounds = coarsen(bounds);
                } else {
                    known = range(r, level, bounds);
                    known_level = level;
                }
                if (cells_in(level, known ? &bounds : nullptr, hit)) return true;
                if (level == WORD_MAX) break;
            }
            return false;
        };
        slong e;
        if (!bin(r, e)) return larger();
        std::array<slong, 4> finest;
        bool representable;
        grid(r, e - 1, finest, &representable);
        if (!representable) return larger();
        // The outward endpoints are the same at all three scales. Extract
        // them once at the finest level, then coarsen integer coordinates.
        const auto base = coarsen(finest);
        if (base[1] - base[0] > 2 || base[3] - base[2] > 2) return larger();
        for (auto i : wide_)
            if (hit(i))
                return true;
        auto b = finest;
        for (slong level = e - 1; level <= e + 1; ++level) {
            for (slong x = b[0]; x <= b[1]; ++x)
                for (slong y = b[2]; y <= b[3]; ++y) {
                    const auto found = cells_.find(key(level, x, y));
                    if (found != cells_.end())
                        for (auto i : found->second)
                            if (hit(i))
                                return true;
                }
            b = coarsen(b);
        }
        return false;
    }
    void insert(const Root &r, size_t index) {
        slong e;
        std::array<slong, 4> b;
        if (!bin(r, e) || !grid(r, e, b)) {
            wide_.push_back(index);
            return;
        }
        for (slong x = b[0]; x <= b[1]; ++x)
            for (slong y = b[2]; y <= b[3]; ++y)
                cells_[key(e, x, y)].push_back(index);
    }
};

} // namespace certpolysolve::detail
