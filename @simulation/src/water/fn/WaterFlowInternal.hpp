#pragma once

#include "water/fn/WaterFlow.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::water {

inline constexpr double kGravity = 9.80665;
inline constexpr double kTwoPi = 6.28318530717958647692;
inline constexpr double kCoreShape = 1.15;
inline constexpr double kManningN = 0.035; // natural gravel/cobble river channel roughness (Chow 1959)

inline double clamp01(double v) { return std::clamp(v, 0.0, 1.0); }

inline double smoothstepD(double a, double b, double x) {
    const double t = clamp01((x - a) / (b - a));
    return t * t * (3.0 - 2.0 * t);
}

// Projects a world-space point (x, z) in local ENU onto the unit sphere S^2.
inline geometry::Vec3 localUnitDir(const geometry::TangentAnchor& anchor, double x, double z) {
    return normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z);
}

struct FlowCell {
    int x;
    int z;
};

enum Face : uint8_t { West = 1, East = 2, North = 4, South = 8 };

struct Neighbor {
    FlowCell offset;
    Face face;
    Face reverse;
};

inline constexpr std::array<Neighbor, 4> neighbors{{
    {{-1, 0}, West, East}, {{1, 0}, East, West}, {{0, -1}, North, South}, {{0, 1}, South, North},
}};

inline FlowCell operator+(FlowCell a, FlowCell b) { return {a.x + b.x, a.z + b.z}; }

inline bool inside(const WaterFlowGrid& grid, FlowCell cell) {
    return cell.x >= 0 && cell.z >= 0 && cell.x < grid.size && cell.z < grid.size;
}

inline size_t indexOf(const WaterFlowGrid& grid, FlowCell cell) {
    return size_t(cell.z) * size_t(grid.size) + size_t(cell.x);
}

inline FlowCell cellAt(const WaterFlowGrid& grid, double x, double z) {
    return {int(std::floor((x - grid.originX) / grid.cell)),
            int(std::floor((z - grid.originZ) / grid.cell))};
}

inline bool hasWetGeometry(const WaterFlowGrid& grid) {
    const auto cells = size_t(grid.size) * size_t(grid.size);
    return grid.size > 1 && grid.cell > 0.0 && grid.waterBody.size() == cells
        && grid.medium.size() == cells && grid.openFaces.size() == cells && grid.waterDepth.size() == cells;
}

inline bool covered(const WaterFlowGrid& grid, double x, double z) {
    const double span = grid.size * grid.cell;
    return x >= grid.originX && x < grid.originX + span && z >= grid.originZ && z < grid.originZ + span;
}

inline bool allows(const WaterFlowGrid& grid, FlowCell cell, Face face) {
    return (grid.openFaces[indexOf(grid, cell)] & face) != 0;
}

inline bool matches(const WaterFlowGrid& grid, FlowCell cell, WaterMedium medium) {
    const size_t i = indexOf(grid, cell);
    return grid.waterBody[i] != 0 && (medium == WaterMedium::Any || grid.medium[i] == medium);
}

enum class WetOwner : uint8_t { Dry, Ocean, Lake, RetainedSea, River };

struct Surface {
    WetOwner owner{WetOwner::Dry};
    double height{ocean::DryWaterLevel};
};

inline WaterMedium wetMedium(WetOwner owner) {
    if (owner == WetOwner::Dry) return WaterMedium::Any;
    return owner == WetOwner::Ocean ? WaterMedium::Marine : WaterMedium::Fresh;
}

inline Surface wetSurface(const WaterFlowTerrain::Column& col, bool hasOcean, double sea) {
    const bool marine = hasOcean && col.oceanConnected && sea > col.ground;
    const bool fresh = col.freshwaterLevel > col.ground + 0.04;
    Surface wet;
    if (fresh && (!marine || col.freshwaterLevel > sea))
        wet = {col.marinePool ? WetOwner::RetainedSea : WetOwner::Lake, col.freshwaterLevel};
    else if (marine)
        wet = {WetOwner::Ocean, sea};
    // At a mouth or confluence there is one upper liquid boundary. Tide
    // applies to the ocean's candidate only, never to the river's own head.
    if (col.riverLevel != ocean::DryWaterLevel &&
        col.riverLevel > col.ground && col.riverLevel >= wet.height)
        return {WetOwner::River, col.riverLevel};
    return wet;
}

struct FlowSolveInputs {
    const terrain::TerrainContext& ctx;
    const geometry::TangentAnchor& anchor;
    const WaterFlowTerrain& cached;
    const std::vector<double>& ground;
    const std::vector<double>& surface;
    const std::vector<double>& discharge;
    const std::vector<WetOwner>& owner;
    double ekmanX{};
    double ekmanZ{};
    double tideUx{};
    double tideUz{};
    double refAirTempC{};
    double refElevM{};
    double centerMeanC{};
    double centerMacroElev{};
};

WaterFlowTerrain::Column terrainAt(const terrain::TerrainContext& ctx, const geometry::TangentAnchor& anchor,
                                   double x, double z, int32_t& hint, double footprint);
bool sameAnchor(const geometry::TangentAnchor& a, const geometry::TangentAnchor& b);
void estimateInlandWindFetch(WaterFlowGrid& grid, double windX, double windZ);
void connectWetFacesAndBodies(WaterFlowGrid& g, const terrain::TerrainContext& ctx, const geometry::TangentAnchor& anchor,
                              WaterFlowTerrain& cached, const std::vector<double>& ground,
                              const std::vector<double>& surface, const std::vector<WetOwner>& owner,
                              bool hasOcean, double baseSea);
bool clearWaterRay(const WaterFlowGrid& grid, double x, double z, double endX, double endZ);
void limitNormalFlow(const WaterFlowGrid& grid, FlowCell cell, double& vx, double& vz);
void limitPointFlow(const WaterFlowGrid& grid, FlowCell cell, double x, double z, double& vx, double& vz);
void solveWaterFlowVelocities(WaterFlowGrid& g, const FlowSolveInputs& in);
void advectPlumeAndVorticity(WaterFlowGrid& g);

} // namespace derivean::water
