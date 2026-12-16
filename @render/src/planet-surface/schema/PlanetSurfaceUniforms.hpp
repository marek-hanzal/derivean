#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 solarIrradianceAndLightingOptions;
    glm::vec4 localObserverAndSolarRadiusRadians;
    glm::uvec4 surfaceGrid;        // xy: origin in cells, z: cells per meter, w: terrain pass.
    glm::uvec4 regionalGeometry{}; // x: wall offset, y: solar shadow possible, z: mixed roofs, w: transition roofs.
    EclipseGeometry localEclipseGeometry{};
    glm::vec4 flashlightOriginOffsetAndRangeMeters{};
    glm::vec4 flashlightDirectionAndPower{};
    glm::vec4 flashlightConeAndReferenceDistance{};
    std::uint32_t voxelGridVisible = 0U;
    std::uint32_t gapOffset = 0U;
    std::uint32_t heightfieldOffset = 0U;
    float cameraExposureScale = 0.94f;
    // x: reference bulk temperature (K), y: quiescent ambient skin temperature (K), z: solidus (K), w: liquidus (K).
    glm::vec4 ambientMoltenSkinParameters{};
};

static_assert(sizeof(PlanetSurfaceUniforms) == 272U);

} // namespace derivean::render::world
