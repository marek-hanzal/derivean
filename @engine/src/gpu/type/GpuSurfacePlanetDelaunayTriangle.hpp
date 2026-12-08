#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

// GPU-aligned (176 bytes) exact spherical Delaunay triangle in the local anchor ENU basis (+X=East, +Y=North, +Z=Up).
// Precomputing dual barycentric basis vectors in FP64 on CPU gives exact 24-bit FP32 barycentric weights
// w_k(p_ENU) = dot(p_ENU, dualBasis_k) with zero catastrophic cancellation across all 3 edges (#107, #95).
struct alignas(16) GpuSurfacePlanetDelaunayTriangle {
    // xyz = (v1 x v2) / det in anchor ENU, w = vertex 0 bedrockElevationMeters [m]
    std::array<float, 4> dualBasis0AndBedrock0{};
    // xyz = (v2 x v0) / det in anchor ENU, w = vertex 1 bedrockElevationMeters [m]
    std::array<float, 4> dualBasis1AndBedrock1{};
    // xyz = (v0 x v1) / det in anchor ENU, w = vertex 2 bedrockElevationMeters [m]
    std::array<float, 4> dualBasis2AndBedrock2{};
    // xyz = vertex 0, 1, 2 authoritative planetary fluidDepthMeters [m], w = reserved
    std::array<float, 4> fluidDepth012{};
    // xyz = vertex 0, 1, 2 conserved column enthalpy (h * theta) high FP32 [m*K], w = reserved
    std::array<float, 4> depthEnthalpyHigh012{};
    // xyz = vertex 0, 1, 2 conserved column enthalpy (h * theta) low FP32 [m*K], w = reserved
    std::array<float, 4> depthEnthalpyLow012{};
    // xyz = chemical crust thickness [m] at the three vertices, w = differentiation enabled (0 or 1)
    std::array<float, 4> chemicalCrustMetersAndDifferentiation{};
    // xyz = authoritative material-table slots at the three vertices, w = reserved
    std::array<std::uint32_t, 4> vertexMaterialIndices{};
    // xyz = column momentum in the anchor's East, North, Up frame [m²/s], w = reserved
    std::array<float, 4> firstVertexColumnMomentumInAnchor{};
    std::array<float, 4> secondVertexColumnMomentumInAnchor{};
    std::array<float, 4> thirdVertexColumnMomentumInAnchor{};
};
static_assert(sizeof(GpuSurfacePlanetDelaunayTriangle) == 176U);

} // namespace derivean::engine::gpu
