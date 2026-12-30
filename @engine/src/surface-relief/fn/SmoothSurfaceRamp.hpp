#pragma once

#include <algorithm>

namespace derivean::engine::surfaceExplorer {

// Evaluates a C1-continuous cubic Hermite ramp across [edgeStart, edgeEnd] with clamped endpoints.
[[nodiscard]] inline double smoothSurfaceRamp(double value, double edgeStart, double edgeEnd) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace derivean::engine::surfaceExplorer
