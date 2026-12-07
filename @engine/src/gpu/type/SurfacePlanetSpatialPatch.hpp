#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::gpu {

inline constexpr std::uint32_t kMaxSurfacePlanetPatchTriangles = 48U;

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
    // xyz = vertex 0, 1, 2 authoritative chemicalCrustThicknessMeters [m], w = Basalt GPU slot (<0 if disabled)
    std::array<float, 4> chemicalCrust012AndBasaltSlot{};
    // xyz = vertex 0, 1, 2 authoritative crustFelsicFraction [0..1], w = Granite GPU slot (<0 if disabled)
    std::array<float, 4> felsicFraction012AndGraniteSlot{};
    // xyz = column momentum in the anchor's East, North, Up frame [m²/s], w = reserved
    std::array<float, 4> firstVertexColumnMomentumInAnchor{};
    std::array<float, 4> secondVertexColumnMomentumInAnchor{};
    std::array<float, 4> thirdVertexColumnMomentumInAnchor{};
};
static_assert(sizeof(GpuSurfacePlanetDelaunayTriangle) == 176U);

// Exact local Delaunay triangulation patch covering Domain 3's +-16.384 km footprint (plus shift margin)
// around a SurfaceAnchor so surface initialization, GPU travel shifts, and LRU-evicted replays evaluate
// the same continuous Delaunay planetary fields for bedrock, depth, enthalpy and momentum (#107, #233).
struct SurfacePlanetSpatialPatch {
    double planetRadiusMeters = 6371000.0;
    double referenceFluidDepthMeters = 2000.0;
    std::uint32_t triangleCount = 0U;
    std::array<GpuSurfacePlanetDelaunayTriangle, kMaxSurfacePlanetPatchTriangles> triangles{};
    bool hasSpatialSamples = false;
};

} // namespace derivean::engine::gpu
