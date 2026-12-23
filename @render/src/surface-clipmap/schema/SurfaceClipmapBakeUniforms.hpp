#pragma once

#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches SurfaceClipmapBakeUniforms in SurfaceClipmapBakeUniforms.slang byte-for-byte (384 bytes).
struct alignas(16) SurfaceClipmapBakeUniforms {
    SurfaceClipmapUniforms surfaceClipmap{};
    // x = ringOriginGridX, y = ringOriginGridY, z = ringIndex, w = anyRingHasOutgoingRadiance (0 or 1).
    glm::ivec4 ringOriginAndIndex{0, 0, 0, 0};
    // x = planetRadiusMeters, y = spacingMeters, z = ringBaseElevationMeters, w = inverseResolution (1/128).
    glm::vec4 planetAndSpacingMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = local Sun unit direction, w = effective solar irradiance scale (0.0 when daylight disabled).
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz = local Moon unit direction, w = effective lunar irradiance scale (0.0 when daylight disabled).
    glm::vec4 localMoonDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    // x = surfaceAtmosphericPressureScale (0 in vacuum), y = atmosphericScaleHeightMeters,
    // z = solarAngularRadiusRadians, w = lunarEclipseUmbraDepth in [0.0, 1.0].
    glm::vec4 atmosphericShellParameters{0.0f, 8400.0f, 0.00465f, 0.0f};
    AtmosphericOpticalUniforms atmosphericOptics{};
};

static_assert(sizeof(SurfaceClipmapBakeUniforms) == 384U, "Keep SurfaceClipmapBakeUniforms 16-byte aligned");

} // namespace derivean::render::world
