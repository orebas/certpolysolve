#pragma once
#include "core/raii.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iterator>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>

namespace certpolysolve::detail {
// All models describe the same source about the same physical point. A count
// of the parent's entire mass holds on every larger contained disk. A lower
// count excludes all smaller disks from containing the whole group. A refused
// test applies only to that precision and leaves both bounds unchanged.
class CountedRadiusSearch {
    slong first_, top_, mass_;
    std::optional<slong> too_small_, sufficient_;
    std::map<slong, slong> proved_;

    void record(slong exponent, slong count) {
        if (count < 0) return;
        if (count > mass_) throw std::logic_error("child exceeds its original-source parent count");
        const auto [it, inserted] = proved_.emplace(exponent, count);
        if ((!inserted && it->second != count) ||
            (it != proved_.begin() && std::prev(it)->second > count) ||
            (std::next(it) != proved_.end() && std::next(it)->second < count))
            throw std::logic_error("inconsistent counts on nested original-source disks");
        if (count == mass_)
            sufficient_ = sufficient_ ? std::min(exponent, *sufficient_) : exponent;
        else
            too_small_ = too_small_ ? std::max(exponent, *too_small_) : exponent;
    }

  public:
    CountedRadiusSearch(slong first, slong top, slong mass) : first_(first), top_(top), mass_(mass) {
        if (first > top || mass < 1) throw std::invalid_argument("invalid counted radius search");
    }
    std::optional<slong> sufficient() const { return sufficient_; }
    bool excluded() const { return too_small_ == top_; }

    template<class Count>
    void refine(slong available_top, const std::vector<slong> &fallback, Count count) {
        // A first fixed radius, the upper bound, binary search among span+1
        // exponents, and at most the four fixed fallbacks. Strict proofs can
        // be reused on the next independently constructed source jet.
        const auto span = static_cast<uint64_t>(top_) - static_cast<uint64_t>(first_);
        const auto max_calls = static_cast<size_t>(2 + std::bit_width(span)) + fallback.size();
        std::vector<slong> attempted;
        const auto ask = [&](slong exponent) -> std::optional<slong> {
            if (exponent < first_ || exponent > available_top) return {};
            const auto known = proved_.find(exponent);
            if (known != proved_.end()) return known->second;
            if (sufficient_ && exponent >= *sufficient_) return mass_;
            if (too_small_ && exponent <= *too_small_) return {};
            if (attempted.size() >= max_calls ||
                std::find(attempted.begin(), attempted.end(), exponent) != attempted.end()) return {};
            attempted.push_back(exponent);
            const auto value = count(exponent);
            if (value) record(exponent, *value);
            return value;
        };
        if (!fallback.empty()) ask(fallback.front());
        if (!sufficient_) ask(available_top);
        while (!excluded()) {
            slong lo = first_, hi = available_top;
            if (too_small_) {
                if (*too_small_ >= hi) break;
                lo = *too_small_ + 1;
            }
            if (sufficient_) {
                if (*sufficient_ <= lo) break;
                hi = std::min(hi, *sufficient_ - 1);
            }
            if (lo > hi) break;
            const auto result = ask(std::midpoint(lo, hi));
            if (!result || *result < 0) break;
        }
        if (!excluded())
            for (const auto exponent : fallback) ask(exponent);
    }
};
} // namespace certpolysolve::detail
