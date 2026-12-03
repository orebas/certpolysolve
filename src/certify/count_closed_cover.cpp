#include "certify/count_closed_cover.hpp"
#include "core/resource_limits.hpp"
#include <algorithm>
#include <set>

namespace certpolysolve::detail {
namespace {
struct Cancelled {};
bool finite(const Root &r) {
    return r.count && acb_is_finite(r.box.value()) &&
           std::all_of(r.endpoints.begin(), r.endpoints.end(),
                       [](const Endpoint &e) { return arf_is_finite(e.value()); });
}
} // namespace

bool preserves_goal_regions(const std::vector<Root> &candidate, bool candidate_complete,
                            const std::vector<Root> &current, const cps_options &options, slong precision) {
    const auto met = [&](const Root &root) { return meets_goal(root, options, precision); };
    return std::none_of(current.begin(), current.end(), met) ||
           (candidate_complete && !candidate.empty() && std::all_of(candidate.begin(), candidate.end(), met));
}

std::optional<std::vector<Root>> close_counted_components(const std::vector<Root> &base,
                                                          std::span<const RootCountLowerBound> lower, slong precision,
                                                          const cps_options &options, CountClosureWork &work) {
    if (base.empty() || lower.empty())
        return std::nullopt;
    const auto poll = [&] {
        if (options.cancelled())
            throw Cancelled{};
    };
    const auto compare = [&](arf_srcptr a, arf_srcptr b) {
        poll();
        ++work.endpoint_comparisons;
        return arf_cmp(a, b);
    };
    try {
        // Starts precede queries, which precede ends: rectangles are closed,
        // including zero-width intervals and queries exactly on an edge.
        enum Kind { Start, Query, End };
        struct Event {
            arf_srcptr x;
            Kind kind;
            size_t index;
        };
        std::vector<Event> events;
        events.reserve(2 * base.size() + lower.size());
        for (size_t i = 0; i < base.size(); ++i) {
            poll();
            if (!finite(base[i]) || compare(base[i].endpoints[0].value(), base[i].endpoints[1].value()) > 0 ||
                compare(base[i].endpoints[2].value(), base[i].endpoints[3].value()) > 0)
                return std::nullopt;
            events.push_back({base[i].endpoints[0].value(), Start, i});
            events.push_back({base[i].endpoints[1].value(), End, i});
        }
        for (size_t i = 0; i < lower.size(); ++i)
            if (finite(lower[i].region))
                events.push_back({lower[i].region.endpoints[0].value(), Query, i});
        std::sort(events.begin(), events.end(), [&](const Event &a, const Event &b) {
            const int order = compare(a.x, b.x);
            return order ? order < 0 : a.kind != b.kind ? a.kind < b.kind : a.index < b.index;
        });
        // Simultaneously active base rectangles have disjoint y intervals.
        // Their lower endpoints therefore support exact point location.
        struct Key {
            arf_srcptr y;
            size_t index;
        };
        const auto less = [&](const Key &a, const Key &b) {
            const int order = compare(a.y, b.y);
            return order ? order < 0 : a.index < b.index;
        };
        std::set<Key, decltype(less)> active(less);
        std::vector<std::vector<size_t>> groups(base.size());
        std::vector<uint64_t> counts(base.size());
        for (const auto &event : events) {
            poll();
            if (event.kind != Query) {
                const auto &r = base[event.index];
                const Key key{r.endpoints[2].value(), event.index};
                if (event.kind == End) {
                    active.erase(key);
                    continue;
                }
                const auto position = active.lower_bound(key);
                if (position != active.end() && compare(position->y, r.endpoints[3].value()) <= 0)
                    return std::nullopt; // invalid, overlapping base
                if (position != active.begin() &&
                    compare(base[std::prev(position)->index].endpoints[3].value(), key.y) >= 0)
                    return std::nullopt;
                active.insert(position, key);
                continue;
            }
            const auto &r = lower[event.index].region;
            auto position = active.upper_bound({r.endpoints[2].value(), SIZE_MAX});
            if (position == active.begin())
                continue;
            const size_t index = std::prev(position)->index;
            const auto &b = base[index];
            ++work.containment_tests;
            if (compare(b.endpoints[0].value(), r.endpoints[0].value()) > 0 ||
                compare(r.endpoints[1].value(), b.endpoints[1].value()) > 0 ||
                compare(b.endpoints[2].value(), r.endpoints[2].value()) > 0 ||
                compare(r.endpoints[3].value(), b.endpoints[3].value()) > 0)
                continue;
            groups[index].push_back(event.index);
            counts[index] = resources::add(counts[index], r.count);
        }
        std::vector<Root> proposed;
        proposed.reserve(base.size() + lower.size());
        uint64_t closed = 0, reused = 0;
        for (size_t i = 0; i < base.size(); ++i) {
            poll();
            std::vector<Root> replacements;
            if (counts[i] == base[i].count) {
                replacements.reserve(groups[i].size());
                for (const auto j : groups[i]) {
                    poll();
                    replacements.push_back(lower[j].region);
                    auto &root = replacements.back();
                    // Closure makes the subset's attributes valid for the
                    // whole region. A parent's proved attribute also applies.
                    if (!root.multiplicity && base[i].multiplicity == base[i].count)
                        root.multiplicity = root.count;
                    if (root.realness == CPS_REAL_UNKNOWN)
                        root.realness = base[i].realness;
                    root.certificate += ";original-source count closure";
                }
                // Overlapping lower bounds cannot be added, even where their
                // nominal sum happens to equal the parent's exact count.
                if (!disjoint(replacements, precision) ||
                    (meets_goal(base[i], options, precision) &&
                     !std::all_of(replacements.begin(), replacements.end(),
                                  [&](const Root &root) { return meets_goal(root, options, precision); })))
                    replacements.clear();
            }
            if (replacements.empty()) {
                ++work.unclosed_components;
                proposed.push_back(base[i]);
            } else {
                ++closed;
                reused += replacements.size();
                for (auto &root : replacements)
                    proposed.push_back(std::move(root));
            }
        }
        poll();
        // A published Root's cached ends can be narrower than its containing
        // Arb box after reboxing. Check the actual output boxes as well.
        if (!closed || !disjoint(proposed, precision))
            return std::nullopt;
        poll();
        work.closed_components += closed;
        work.reused_regions += reused;
        return proposed;
    } catch (const Cancelled &) {
        work.cancelled = true;
        return std::nullopt;
    }
}
} // namespace certpolysolve::detail
