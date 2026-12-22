#pragma once

#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches SurfaceClipmapBakeUniforms in SurfaceClipmapBakeUniforms.slang.
struct SurfaceClipmapBakeUniforms {
    SurfaceClipmapUniforms surfaceClipmap{};
    // x = ringOriginGridX, y = ringOriginGridY, z = ringIndex, w = anyRingHasOutgoingRadiance (0 or 1).
    glm::ivec4 ringOriginAndIndex{0, 0, 0, 0};
    // x = planetRadiusMeters, y = spacingMeters, z = ringBaseElevationMeters, w = inverseResolution (1/128).
    glm::vec4 planetAndSpacingMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = local Sun unit direction, w = effective solar irradiance scale (0.0 when daylight disabled).
    glm::vec4 localSunDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz = local Moon unit direction, w = effective lunar irradiance scale (0.0 when daylight disabled).
    glm::vec4 localMoonDirectionAndIrradiance{0.0f, 1.0f, 0.0f, 0.0f};
    // rgb = Beer-Lambert atmospheric spectral solar transmittance tint (1,1,1 in vacuum; warm golden-orange at sunset).
    glm::vec4 solarAtmosphericColorAndReserved{1.0f, 1.0f, 1.0f, 0.0f};
};

static_assert(sizeof(SurfaceClipmapBakeUniforms) == 208U, "Keep SurfaceClipmapBakeUniforms 16-byte aligned");

} // namespace derivean::render::world
