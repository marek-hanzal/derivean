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
};

} // namespace derivean::render::world
