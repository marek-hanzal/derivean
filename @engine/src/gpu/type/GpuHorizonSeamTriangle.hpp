#pragma once

#include "gpu/type/SurfacePlanetSpatialPatch.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

inline constexpr std::uint32_t kMaxHorizonSeamTriangles = kMaxSurfacePlanetPatchTriangles;

// Compact 48-byte spherical Delaunay triangle in the active surface anchor's ENU basis,
// shared identically by SurfaceEmitVisibleQuads, SurfaceShadowGpu, and SurfaceProbe (#108).
struct alignas(16) GpuHorizonSeamTriangle {
    std::array<float, 3> dualBasis0{};
    std::uint32_t cellIndex0 = 0U;
    std::array<float, 3> dualBasis1{};
    std::uint32_t cellIndex1 = 0U;
    std::array<float, 3> dualBasis2{};
    std::uint32_t cellIndex2 = 0U;
};
static_assert(sizeof(GpuHorizonSeamTriangle) == 48U);

} // namespace derivean::engine::gpu
