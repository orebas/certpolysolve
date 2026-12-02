#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

namespace certpolysolve::detail {
// A remembered refusal refers to one owner's last binary64 point at the current
// precision and goal. Its overflow witness is replaced with that point even
// when the new cohort has no reason to investigate the cause of failure.
class FinisherTierRefusals {
  public:
    using Point = std::array<double, 2>;

    void remember(std::size_t owner, Point point, bool witnessed_overflow) {
        // Allocate the optional cause first. If growing the points then
        // throws, the new entries still carry no range witness.
        if (witnessed_overflow && overflow_.size() <= owner) overflow_.resize(owner + 1);
        if (points_.size() <= owner) {
            const double unknown = std::numeric_limits<double>::quiet_NaN();
            points_.resize(owner + 1, {unknown, unknown});
        }
        points_[owner] = point;
        if (owner < overflow_.size()) overflow_[owner] = witnessed_overflow;
    }
    const Point *last_point(std::size_t owner) const {
        return owner < points_.size() ? &points_[owner] : nullptr;
    }
    bool last_overflowed(std::size_t owner) const {
        return owner < overflow_.size() && overflow_[owner];
    }
    void clear() {
        points_.clear();
        overflow_.clear();
    }
  private:
    std::vector<Point> points_;
    std::vector<bool> overflow_;
};
} // namespace certpolysolve::detail
