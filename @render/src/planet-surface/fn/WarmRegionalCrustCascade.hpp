#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <glm/geometric.hpp>

namespace derivean::render::world {

[[nodiscard]] inline bool isHighSpeedCascadeFlight(const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && glm::length(explorer.lastObservedFlightVelocityMetersPerSecond) > 150.0;
}

inline void warmRegionalCrustCascadeForExplorer(const engine::surfaceExplorer::SurfaceRelief* /*relief*/,
                                                const engine::surfaceExplorer::SurfaceExplorer& /*explorer*/,
                                                double /*radiusMeters*/, core::WorkQueue* /*workQueue*/) noexcept {
}

} // namespace derivean::render::world
