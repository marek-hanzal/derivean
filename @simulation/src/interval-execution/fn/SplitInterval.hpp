#pragma once
#include "interval/fn/Intervals.hpp"
#include <string>
#include <utility>

namespace derivean::simulation::interval {
// Transfer the cut before constructing either child. A coupled root can use a different local frame.
[[nodiscard]] inline std::expected<std::pair<Interval, Interval>, std::string> splitInterval(
    const Interval& current, const IntervalPosition& position, const Interval& supersededRemainder = {}) {
    auto parent = current;
    if (supersededRemainder) {
        // Replace a provisional cut only within its original pair. Never join across another boundary.
        const auto left = intervalBounds(current);
        const auto right = intervalBounds(supersededRemainder);
        if (!left || !right || !left->parent || left->parent != right->parent || left->begin != LocalCoordinate{0, 1} ||
            left->end != right->begin || right->end != LocalCoordinate{1, 1}) {
            return std::unexpected("replacement requires the original pair of children");
        }
        parent = left->parent;
    }
    const auto cut = transferPosition(position, parent);
    if (!cut) {
        return std::unexpected("cut outside coupled interval");
    }
    auto first = subinterval(parent, {0, 1}, cut->coordinate);
    auto last = subinterval(parent, cut->coordinate, {1, 1});
    if (!first || !last) {
        return std::unexpected("subdivision did not progress or exhausted precision");
    }
    return std::pair{std::move(*first), std::move(*last)};
}
} // namespace derivean::simulation::interval
