#pragma once

#include "gpu/type/GpuHorizonSeamTriangle.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

// Builds up to 48 closest live spherical Delaunay triangles in the active surface anchor's ENU basis
// so D3 outer-collar rendering (SurfaceEmitVisibleQuads), shadows (SurfaceShadowGpu), and GPU probing
// (SurfaceProbe) evaluate the exact same continuous planetary elevation (#108).
[[nodiscard]] std::uint32_t buildHorizonSeamPatchTriangles(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::array<GpuHorizonSeamTriangle, kMaxHorizonSeamTriangles>& outTriangles
) noexcept;

} // namespace derivean::engine::gpu
