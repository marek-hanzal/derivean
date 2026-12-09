#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

// Inspect each occupied column entered by the path. Sample inside the column and test the feet at entry.
template <typename BlocksMovement>
[[nodiscard]] double findSurfaceVoxelMovementLimit(glm::dvec2 startMeters, glm::dvec2 endMeters,
    const BlocksMovement& blocksMovement) noexcept {
    const auto displacement = endMeters - startMeters;
    if (displacement == glm::dvec2{}) return 1.0;
    const auto start = startMeters * static_cast<double>(surfaceCellsPerMeter);
    const auto delta = displacement * static_cast<double>(surfaceCellsPerMeter);
    const auto firstCrossing = [](double coordinate, double distance) {
        if (distance == 0.0) return std::numeric_limits<double>::infinity();
        return (std::floor(coordinate) + static_cast<double>(distance > 0.0) - coordinate) / distance;
    };
    glm::dvec2 crossing{firstCrossing(start.x, delta.x), firstCrossing(start.y, delta.y)};
    const glm::dvec2 increment = 1.0 / glm::abs(delta);

    const auto beforeFace = [&](double entry) {
        // Stay just on the approach side despite rounding when converting back to chart metres.
        constexpr double clearanceMeters = 1e-6;
        return std::max(0.0, entry - clearanceMeters / glm::length(displacement));
    };
    const auto restrictToOpenPosition = [&](double allowed, double blocked) {
        // The small laboratory patches have their own chart. Refine the non-aligned final contact.
        if (blocksMovement(startMeters + allowed * displacement, allowed)) allowed = 0.0;
        constexpr int refinements = 32;
        for (int iteration = 0; iteration < refinements; ++iteration) {
            const double middle = 0.5 * (allowed + blocked);
            if (blocksMovement(startMeters + middle * displacement, middle)) blocked = middle;
            else allowed = middle;
        }
        return allowed;
    };
    double lastClear = 0.0;
    while (std::min(crossing.x, crossing.y) < 1.0) {
        const double entry = std::min(crossing.x, crossing.y);
        if (crossing.x == entry) crossing.x += increment.x;
        if (crossing.y == entry) crossing.y += increment.y;
        const double exit = std::min({1.0, crossing.x, crossing.y});
        const double sample = 0.5 * (entry + exit);
        if (blocksMovement(startMeters + sample * displacement, entry)) {
            const double approach = beforeFace(entry);
            if (!blocksMovement(startMeters + approach * displacement, approach)) return approach;
            return restrictToOpenPosition(lastClear, approach);
        }
        lastClear = sample;
    }
    // A voxel face can coincide with the endpoint, or belong to a patch with its own local chart.
    return blocksMovement(endMeters, 1.0) ? restrictToOpenPosition(lastClear, 1.0) : 1.0;
}

} // namespace derivean::engine::surfaceExplorer
