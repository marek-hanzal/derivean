#pragma once

#include "geometry/type/TangentAnchor.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean {

// Surface material classification bits stored in `HorizonVertex::flags`.
inline constexpr uint32_t HorizonFlagWater  = 1u << 0; // open ocean, saline pool, lake, or river water surface
inline constexpr uint32_t HorizonFlagIce    = 1u << 1; // floating sea-ice, glacier ice, or alpine snowpack
inline constexpr uint32_t HorizonFlagSkirt  = 1u << 2; // vertical seam-sealing skirt vertex (inner cutout or outer rim)
inline constexpr uint32_t HorizonFlagMolten = 1u << 3; // exposed molten lava or primordial magma surface

// Single vertex of the concentric distant 3D terrain & ocean horizon mesh.
// Positions are stored in exact ECEF-projected local tangent metres relative to `HorizonMeshData::origin`
// (already incorporating exact spherical planetary curvature drop).
struct HorizonVertex {
    std::array<float, 3> pos{};      // xyz in curved local tangent metres relative to HorizonMeshData::origin
    float distanceFade{};            // [0..1] radial horizon fade (0 at inner cutout, 1 at outer horizon)
    std::array<float, 3> normal{};   // smooth outward unit surface normal in local tangent frame
    float roughness{0.85f};          // [0..1] surface roughness (low on water/ice, high on rock/soil)
    std::array<float, 3> color{};    // linear RGB authoritative surface material albedo (or ocean depth tint)
    uint32_t flags{};                // HorizonFlag* bitmask
};
static_assert(sizeof(HorizonVertex) == 48);

// Configuration for the concentric power-of-2 clipmap horizon mesh (Losasso & Hoppe 2004).
struct HorizonMeshConfig {
    double innerHalfExtentM{112.0};  // square half-extent of inner cutout around streamed voxels (m)
    int ringCount{10};               // concentric power-of-2 rings (112 m * 2^10 = 114.7 km horizon)
    int cellsPerHalfRing{14};        // even cell count from center to inner ring edge (ring 0 step = 8 m)
    double innerSkirtDepthM{48.0};   // downward skirt depth along inner cutout boundary to seal voxel seam (m)
    double outerSkirtDepthM{240.0};  // downward skirt depth along outermost horizon perimeter (m)
};

// Immutable snapshot of the concentric distant terrain + ocean horizon mesh published onto Frame.
struct HorizonMeshData {
    uint64_t revision{};
    uint64_t anchorEpoch{};
    std::array<double, 3> origin{};  // (centerX, 0.0, centerZ) in active TangentAnchor local coordinates (m)
    double innerHalfExtentM{};       // half-extent of inner square cutout (m)
    double outerHalfExtentM{};       // half-extent of outermost ring (m)
    double planetRadiusM{};          // planet radius R used for exact ECEF curvature projection (m)
    double seaLevelM{};              // authoritative sea level datum (m)
    int ringCount{};
    uint32_t terrainIndexCount{};    // index count of non-skirt surface triangles (skirts follow after)
    std::vector<HorizonVertex> vertices;
    std::vector<uint32_t> indices;
    double buildMs{};                // CPU generation duration (ms) for telemetry

    [[nodiscard]] bool empty() const noexcept { return vertices.empty() || indices.empty(); }
};

} // namespace derivean
