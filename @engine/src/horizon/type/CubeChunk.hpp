#pragma once

#include "sphere/fn/SphereQuery.hpp"
#include "voxel/type/Mesh.hpp"

namespace derivean {

inline constexpr int CubeSide = 32;          // cubes along every edge of a chunk
inline constexpr int FinestCubes = 2;        // 0.5 m; the levels below are the voxels themselves
inline constexpr int CoarsestCubes = 13;     // 1024 m cubes reaching across the horizon
inline constexpr int CubeLevelCount = CoarsestCubes - FinestCubes + 1;
inline constexpr size_t FarDataLevels = 5;   // 0..4 compatibility bucket array for Frame/HUD

inline constexpr double edgeOf(int level) { return double(VoxelSize) * double(1 << level); }

struct CubeKey {
    int level{};
    int32_t x{}, z{};
    bool operator==(const CubeKey&) const = default;
};

struct WaterSheet {
    double level{};   // m
    FaceMesh faces;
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

// Direct lock-free 3D spherical cube column builder in the active ENU tangent frame.
CubeColumn buildCubes(const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor, CubeKey key);

} // namespace derivean
