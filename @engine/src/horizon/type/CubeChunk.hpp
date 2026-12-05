#pragma once

#include "planet/fn/WorldQuery.hpp"
#include "voxel/type/Mesh.hpp"

namespace derivean {

inline constexpr int CubeSide = 32;          // cubes along every edge of a chunk
inline constexpr int FinestCubes = 1;        // 0.25 m; gentle 2x step from 0.125 m voxels
inline constexpr int CoarsestCubes = 5;      // 4 m cubes (0.5 m vertical step) bridging local voxels to distant HorizonMesh
inline constexpr int CubeLevelCount = CoarsestCubes - FinestCubes + 1;
inline constexpr size_t FarDataLevels = 5;   // 0..4 compatibility bucket array for Frame/HUD

inline constexpr double edgeOf(int level) { return double(VoxelSize) * double(1 << level); }
// Anisotropic Distant-Horizons vertical resolution: keeps fine vertical terrain steps (2x-8x finer than
// horizontal cube width on coarse levels) so distant hills never hop vertically across LOD boundaries.
inline constexpr double yEdgeOf(int level) {
    const int drop = level <= 1 ? 0 : (level <= 2 ? 1 : (level <= 4 ? 2 : 3));
    return edgeOf(level - drop);
}

struct CubeKey {
    int level{};
    int32_t x{}, z{};
    bool operator==(const CubeKey&) const = default;
};

struct WaterSheet {
    double level{};   // m
    FaceMesh faces;
    bool openOcean{}; // participates in tides and open-water swell
    bool saline{};   // marine optical medium, including detached marine pools
};

struct CubeChunk {
    uint32_t id{};
    int level{};
    Cell at{};
    FaceMesh faces;
    std::vector<WaterSheet> water;
    uint8_t dataLevel{4};   // always final spherical ground data
};

struct CubeColumn {
    CubeKey key;
    uint64_t ticket{};
    uint64_t epoch{};
    std::vector<CubeChunk> chunks;
    uint64_t detail{1};
    size_t faces{};
    double milliseconds{};
};

namespace geomorphology {
struct CascadeSampleProvider;
} // namespace geomorphology

// Direct lock-free 3D spherical cube column builder in the active ENU tangent frame.
CubeColumn buildCubes(const planet::Planet& planet, const geometry::TangentAnchor& anchor, CubeKey key,
                      const geomorphology::CascadeSampleProvider* cascade = nullptr);

} // namespace derivean
