#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 emissionRadianceAndSolarIrradianceScale;
    glm::uvec4 surfaceGrid;        // xy: origin in cells, z: cells per metre, w: terrain pass.
    glm::uvec4 regionalGeometry{}; // x: wall offset, y: solar shadow possible, z: mixed roofs, w: transition roofs.
                                   // Offsets count float4 words.
    EclipseGeometry localEclipseGeometry{};
    std::uint32_t voxelGridVisible = 0U;
};

static_assert(sizeof(PlanetSurfaceUniforms) == 192U);

} // namespace derivean::render::world
