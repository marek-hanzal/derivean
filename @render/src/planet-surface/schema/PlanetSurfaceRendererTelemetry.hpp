#pragma once

#include <cstdint>

namespace derivean::render::world {

// Read-only snapshot of live surface renderer occupancy and GPU command-encoding telemetry.
struct PlanetSurfaceRendererTelemetry {
    std::uint32_t brickPoolUsedCount = 0U;
    std::uint32_t brickPoolCapacityCount = 0U;
    std::uint32_t activeMeshletCount = 0U;
    std::uint32_t activeSurfelBrickCount = 0U;
    std::uint32_t activeSurfelCount = 0U;
    double lastGpuEncodeMilliseconds = 0.0;
};

} // namespace derivean::render::world
