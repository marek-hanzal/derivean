#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec2.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

// The caller tests the endpoints. Sample the interior of every cell between successive grid crossings.
template <typename BlocksMovement>
[[nodiscard]] bool anyCrossedSurfaceVoxel(glm::dvec2 startMeters, glm::dvec2 endMeters, const BlocksMovement& blocksMovement) noexcept {
    const auto start = startMeters * static_cast<double>(surfaceCellsPerMeter);
    const auto end = endMeters * static_cast<double>(surfaceCellsPerMeter);
    if (glm::floor(start) == glm::floor(end)) return false;

    const auto delta = end - start;
    const auto firstCrossing = [](double coordinate, double distance) {
        if (distance == 0.0) return std::numeric_limits<double>::infinity();
        return (std::floor(coordinate) + static_cast<double>(distance > 0.0) - coordinate) / distance;
    };
    glm::dvec2 crossing{firstCrossing(start.x, delta.x), firstCrossing(start.y, delta.y)};
    const glm::dvec2 increment = 1.0 / glm::abs(delta);

    while (std::min(crossing.x, crossing.y) < 1.0) {
        const double entry = std::min(crossing.x, crossing.y);
        if (crossing.x == entry) crossing.x += increment.x;
        if (crossing.y == entry) crossing.y += increment.y;
        const double exit = std::min({1.0, crossing.x, crossing.y});
        const double fraction = 0.5 * (entry + exit);
        if (blocksMovement(startMeters + fraction * (endMeters - startMeters))) return true;
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer
