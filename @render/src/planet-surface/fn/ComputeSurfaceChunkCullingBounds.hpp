#pragma once

#include "surface-chunk-cache/schema/SurfaceChunkCullingCache.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <array>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render::world {

// Computes the 5 canonical chart sample points (center + 4 corners), unit radial directions, and maximum corner angular
// radius for one surface chunk.
void computeChunkChartSampleDirections(const engine::surfaceExplorer::SurfaceChunk& chunk, double planetRadiusMeters,
                                       std::array<glm::dvec2, 5U>& chartPointsOut,
                                       std::array<glm::dvec3, 5U>& sampleDirectionsOut,
                                       double* chunkAngularRadiusOut = nullptr) noexcept;

// Computes the exact bounding sphere enclosing the 5 chart sample columns across [minimumElevationMeters,
// maximumElevationMeters] on the spherical planetary chart.
void computeChunkBoundingSphereForSamples(const std::array<glm::dvec2, 5U>& chartPoints,
                                          const std::array<glm::dvec3, 5U>& sampleDirections, double planetRadiusMeters,
                                          double minimumElevationMeters, double maximumElevationMeters,
                                          glm::dvec3& boundingCenterMetersOut,
                                          double& boundingRadiusMetersOut) noexcept;

// Computes tight spherical and frustum bounding volumes for one surface chunk using 5-point elevation bounds
// (safely padded for <= 12 m overhang cavities when planetary->hasSurfaceGaps is true).
[[nodiscard]] SurfaceChunkCullingBounds computeChunkStaticCullingBounds(
    const engine::surfaceExplorer::SurfaceChunk& chunk, double planetRadiusMeters, double globalMinimumElevation,
    double globalMaximumElevation, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::SurfaceExplorer* explorer, std::uint32_t& triangleHint) noexcept;

// Resolves culling bounds for every chunk in streamChunks, parallelizing cold-cache misses across workQueue
// so 4,096 m chart reanchors incur zero single-threaded culling stalls.
void resolveStreamChunkCullingBounds(std::span<const engine::surfaceExplorer::SurfaceChunk> streamChunks,
                                     double planetRadiusMeters, double staticGlobalMinimumElevation,
                                     double staticGlobalMaximumElevation,
                                     const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                     const engine::surfaceExplorer::SurfaceExplorer* explorer,
                                     SurfaceChunkCullingCache* cullingCache, core::WorkQueue* workQueue,
                                     std::vector<SurfaceChunkCullingBounds>& resolvedBoundsOut);

} // namespace derivean::render::world
