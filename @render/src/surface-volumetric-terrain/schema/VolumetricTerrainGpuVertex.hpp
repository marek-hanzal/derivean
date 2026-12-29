#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Compact 48-byte (3 x float4) GPU vertex for 3D Dual Contouring volumetric terrain bricks:
// - positionChartAndPackedMaterial: .xyz = chart (east, elevation, south) meters,
//   .w = safe-float bit-packed (8b AO, 4b primaryClass, 4b secondaryClass, 4b secondaryBlend, 4b strataPhase, 4b
//   wetness).
// - octahedralNormalAndThermalAlbedo: .xy = Cigolle et al. (2014) octahedral chart normal,
//   .z = safe-float packed temperature + optical attributes + molten flag, .w = safe-float packed linear albedo + snow.
// - stratigraphicAndFractureAttributes: .x = warped 3D stratigraphicHeightOffsetMeters (0.0 for legacy archetypes),
//   .y = fractureProximity [0..1], .z = layerHardness [0..1], .w = mantleCoverWeight [0..1].
struct alignas(16) VolumetricTerrainGpuVertex {
    glm::vec4 positionChartAndPackedMaterial{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 octahedralNormalAndThermalAlbedo{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 stratigraphicAndFractureAttributes{0.0f, 0.0f, 0.5f, 0.0f};
};

static_assert(sizeof(VolumetricTerrainGpuVertex) == 48U);

} // namespace derivean::render::world
