#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Compact 32-byte (2 x float4) GPU vertex for Band B breakline-aligned adaptive meshlets:
// - positionChartAndSteepShellWeight: .xyz = chart (east, elevation, south) meters,
//   .w = steep bare-bedrock stratigraphic shell raymarching weight in [0, 1] (0 on gentle or soil-covered slopes).
// - octahedralNormalAndThermalAlbedo: .xy = Cigolle et al. (2014) octahedral chart unit normal,
//   .z = safe-float packed temperature + dielectric optical channels, .w = safe-float packed linear albedo + snow.
struct alignas(16) BreaklineMeshletGpuVertex {
    glm::vec4 positionChartAndSteepShellWeight{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 octahedralNormalAndThermalAlbedo{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(BreaklineMeshletGpuVertex) == 32U);

} // namespace derivean::render::world
