#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// 16-byte aligned uniform block matching SurfaceApplyModification.comp.slang (#113).
struct alignas(16) SurfaceModificationUniforms {
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 domainRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 domainRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = modification center projected into active anchor East-North-Up unit sphere, w = radiusMeters
    glm::vec4 centerEastNorthUpAndRadiusMeters{0.0f, 0.0f, 1.0f, 0.0f};
    // x = planetRadiusMeters, y = bedrockElevationDeltaMeters, z = fluidDepthDeltaMeters, w = smoothCosineFalloffFlag
    glm::vec4 planetRadiusAndElevationDeltas{6371000.0f, 0.0f, 0.0f, 0.0f};
    // x = overrideTemperatureKelvin (<0 unused), y = overrideGpuMaterialIndex (<0 unused),
    // z = radiativeFloorTemperatureKelvin (<0 disabled), w = reserved
    glm::vec4 thermalAndMaterialOverrides{-1.0f, -1.0f, 2.7255f, 0.0f};
};
static_assert(sizeof(SurfaceModificationUniforms) == 112U);

} // namespace derivean::render::simulation
