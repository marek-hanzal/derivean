#pragma once
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>

namespace derivean::engine::planetDiagnostics::detail {
inline void accumulateDifference(world::CompensatedSum& sum, double before, double after) {
    // Cancel unchanged inputs before they can disturb the accumulated rounding residual.
    if (before == after) {
        return;
    }
    if (before == 0 || after == 0) {
        world::accumulate(sum, after - before);
        return;
    }
    const auto [difference, remainder] = world::exactSum(after, -before);
    if (std::isfinite(difference) && std::isfinite(remainder)) {
        world::accumulate(sum, difference);
        world::accumulate(sum, remainder);
    } else {
        world::accumulate(sum, -before);
        world::accumulate(sum, after);
    }
}
} // namespace derivean::engine::planetDiagnostics::detail
