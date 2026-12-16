#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceChunkCullingBounds {
    glm::dvec3 centerDirectionUnit{};
    glm::dvec3 boundingCenterMeters{};
    double chunkAngularRadiusRadians = 0.0;
    double boundingRadiusMeters = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    std::uint64_t lastUsedFrame = 0U;
    // Set when high-speed non-blocking culling observed a cold cascade tile so bounds self-heal once warm.
    bool bakedWithNonBlockingFallback = false;
};

} // namespace derivean::render::world
