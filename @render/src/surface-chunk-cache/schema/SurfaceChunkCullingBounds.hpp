#pragma once

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

struct SurfaceChunkCullingBounds {
    glm::dvec3 centerDirectionUnit{};
    glm::dvec3 boundingCenterMeters{};
    double chunkAngularRadiusRadians = 0.0;
    double boundingRadiusMeters = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double targetMinimumElevationMeters = 0.0;
    double targetMaximumElevationMeters = 0.0;
    double previousMinimumElevationMeters = 0.0;
    double previousMaximumElevationMeters = 0.0;
    double unionExpiryDisplayTimeSeconds = 0.0;
    std::vector<std::uint64_t> touchedCascadeTileKeys;
    std::uint64_t bakedCascadeVersion = 0U;
    std::uint64_t bakedCascadePresenceHash = 0U;
    std::uint64_t lastUsedFrame = 0U;
    // Set when high-speed non-blocking culling observed a cold cascade tile so bounds self-heal once warm.
    bool bakedWithNonBlockingFallback = false;
    bool hasActiveElevationUnion = false;
};

} // namespace derivean::render::world
