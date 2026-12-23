#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Compact Pass 2 translucent water uniform block mirrored bit-for-bit in
// @render/shader/planet-surface/PlanetWaterPassUniforms.slang (bound at uniform slot 1).
struct alignas(16) PlanetWaterPassUniforms {
    // xy: viewport origin in render-target pixels, zw: inverse depth/opaque copy size (1 / width, 1 / height).
    glm::vec4 viewportOriginAndInverseDepthSize{0.0f, 0.0f, 1.0f / 1440.0f, 1.0f / 900.0f};
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrPipeline (> 0.5), w: hasOpaqueSceneCopies (> 0.5).
    glm::vec4 projectionNearFarAndOutputFlags{0.06f, 262'144.0f, 1.0f, 1.0f};
    // xyz: normalized camera look direction in chart coordinates, w: reserved (0.0).
    glm::vec4 cameraLookChartAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    // x: record offset words in surfaceGeometry storage buffer, y: viewportWidthPixels (0 -> full target),
    // z: viewportHeightPixels (0 -> full target), w: geometry mode (0 = continuous heightfield, 1 = 3D voxel roof,
    // 2 = 3D translucent vertical water wall).
    glm::uvec4 waterGeometryOffsets{0U, 0U, 0U, 0U};
};

static_assert(sizeof(PlanetWaterPassUniforms) == 64U);

} // namespace derivean::render::world
