#pragma once

#include "geometry/fn/TangentAnchor.hpp"
#include "voxel/type/Cover.hpp"

#include <optional>
#include <span>
#include <vector>

namespace derivean {

struct Game;

struct CoverDeposit {
    Cell surface;
    int sixteenths{};
};

struct StashedTerrainCover {
    geometry::Vec3 ecef;
    SurfaceCover layer;
};

struct TerrainCoverProjection {
    std::vector<StashedTerrainCover> distant;
    std::unordered_map<Cell, std::vector<StashedTerrainCover>, CellHash> pending;
    std::unordered_map<Cell, std::vector<StashedTerrainCover>, CellHash> projected;
};

// Highest exposed and dry solid voxel in an authoritative, resolved stream column.
std::optional<Cell> coverSurface(const Game& game, int x, int z);
std::optional<geometry::Vec3> projectedCoverOrigin(const Game& game, Cell surface);
// Deposits on the exposed top, turning each group of 16 sixteenths into a terrain voxel.
// The return value, or sixteenths field after a batch, is the amount accepted.
int depositCover(Game& game, Cell surface, Material material, int sixteenths);
void depositCover(Game& game, Material material, std::span<CoverDeposit> deposits);

void reanchorTerrainCover(Game& game, const geometry::TangentAnchor& previous);
void restoreTerrainCover(Game& game);

} // namespace derivean
