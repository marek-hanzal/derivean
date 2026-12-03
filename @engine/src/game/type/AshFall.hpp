#pragma once

#include "geometry/type/Vec3.hpp"
#include "voxel/type/Grid.hpp"

#include <limits>
#include <unordered_map>
#include <vector>

namespace derivean {

struct Game;
struct AshFallStamp {
    geometry::Vec3 position;
    int sixteenths{};
};

struct SettledAshTile {
    uint64_t streamTicket{};
    int sixteenths{};
    double retryAt{std::numeric_limits<double>::infinity()};
};

// The air owns cumulative kg/m². These records remember how much of it entered each voxel column.
struct AshFallState {
    std::vector<AshFallStamp> world;
    std::unordered_map<Cell, size_t, CellHash> applied;
    std::unordered_map<Cell, std::vector<size_t>, CellHash> aliases;
    std::unordered_map<Cell, SettledAshTile, CellHash> checked;
    std::vector<Cell> pending;
    size_t next{};
    size_t builtColumns{};
    uint64_t fallRevision{};
    Cell streamCenter{};
    double nextRetry{std::numeric_limits<double>::infinity()};
};

void reanchorAshFall(Game& game);
void advanceAshFall(Game& game);

} // namespace derivean
