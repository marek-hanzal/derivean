#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Compact 32-byte (2 x float4) GPU vertex for Band C curved spherical horizon ring geometry (65.5..262.1 km):
// - positionChartAndDistantShadowVisibility: .xyz = chart (east, ridge-preserving elevation, south) meters,
//   .w = precomputed distant-ridge horizon shadow visibility in [0, 1].
// - octahedralNormalAndThermalAlbedo: .xy = Cigolle et al. (2014) octahedral curved world unit normal,
//   .z = safe-float packed temperature + dielectric optical channels, .w = safe-float packed linear albedo + snow.
struct alignas(16) HorizonRingGpuVertex {
    glm::vec4 positionChartAndDistantShadowVisibility{0.0f, 0.0f, 0.0f, 1.0f};
    glm::vec4 octahedralNormalAndThermalAlbedo{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(HorizonRingGpuVertex) == 32U);

} // namespace derivean::render::world
