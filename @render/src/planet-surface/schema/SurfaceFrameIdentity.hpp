#pragma once

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
struct SurfaceRelief;
struct SurfaceTerrainCacheRevision;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render::world {

// Unified chart-frame and planetary matter/overlay identity invalidating cached GPU clipmaps, meshlets, Sparse SDF
// bricks, Hi-Z history, and near-field instances cleanly on planet switches, chart reanchors, or authoritative relief
// mutations while remaining stable during ambient water wave animation.
struct SurfaceFrameIdentity {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    std::uint64_t liveLocalFlowRevision = 0U;
    std::uint64_t localFlowModeRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    std::uint64_t chartIdentityHash = 0U;
    glm::dvec3 chartEastAxis{1.0, 0.0, 0.0};
    glm::dvec3 chartUpAxis{0.0, 1.0, 0.0};
    glm::dvec3 chartSouthAxis{0.0, 0.0, 1.0};
    glm::uvec2 surfaceGridOriginCells{0U, 0U};
    double planetRadiusMeters = 0.0;

    [[nodiscard]] bool matchesChartFrame(const SurfaceFrameIdentity& other) const noexcept {
        return initialized == other.initialized && planetSeed == other.planetSeed &&
               sourceRunIdentity == other.sourceRunIdentity && landingGeneration == other.landingGeneration &&
               chartEastAxis == other.chartEastAxis && chartUpAxis == other.chartUpAxis &&
               chartSouthAxis == other.chartSouthAxis && surfaceGridOriginCells == other.surfaceGridOriginCells &&
               planetRadiusMeters == other.planetRadiusMeters;
    }

    [[nodiscard]] bool matchesSolidSurface(const SurfaceFrameIdentity& other) const noexcept {
        return matchesChartFrame(other) && sourceMatterRevision == other.sourceMatterRevision &&
               liveOverlayRevision == other.liveOverlayRevision && chartIdentityHash == other.chartIdentityHash;
    }

    [[nodiscard]] bool operator==(const SurfaceFrameIdentity&) const noexcept = default;
};

[[nodiscard]] std::uint64_t computeSurfaceLiveOverlayRevision(
    const engine::surfaceExplorer::SurfaceTerrainCacheRevision& cacheRevision,
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

// Tracks localFlow attachment, detachment, fluidKind, and ambientOnly independently of liveOverlayRevision so
// mid-flight shoreline/altitude transitions perform scoped dirty-rect updates instead of nuking all 7 clipmap rings,
// Band A SDF bricks, and Band B/C solid meshlets.
[[nodiscard]] std::uint64_t computeSurfaceLocalFlowModeRevision(
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

[[nodiscard]] std::uint64_t computeSurfaceChartIdentityHash(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                            const engine::surfaceExplorer::SurfaceRelief& relief,
                                                            double planetRadiusMeters,
                                                            std::uint64_t landingGeneration) noexcept;

[[nodiscard]] SurfaceFrameIdentity makeSurfaceFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                            const engine::surfaceExplorer::SurfaceRelief& relief,
                                                            double planetRadiusMeters,
                                                            std::uint64_t landingGeneration) noexcept;

} // namespace derivean::render::world
