#pragma once

#include "horizon/type/CubeChunk.hpp"
#include "nature/type/Mailbox.hpp"
#include "terrain/type/TerrainRegion.hpp"

#include <array>
#include <deque>
#include <memory>
#include <optional>
#include <span>
#include <unordered_map>

namespace derivean {

class Nature;

// Shared authoritative handoff boundary (half-extent from observer, m) between near-field FarCubes
// (levels FinestCubes..CoarsestCubes, up to 1536 m per side) and the smooth distant 3D HorizonMesh
// (768 m .. 114.7 km). Both FarCubes and HorizonTerrainRenderer obey this single source of truth.
inline constexpr double HorizonHandoffHalfExtentM = 768.0;
inline constexpr double CubeView = HorizonHandoffHalfExtentM;
inline constexpr int CubeBand = 4;          // overlap cubes beyond a level's box

struct CubeSlot {
    std::vector<uint32_t> shown;
    uint64_t detail{};
    uint8_t dataLevel{4};
    uint64_t ticket{};
    std::unique_ptr<CubeColumn> built;
    bool dirty{};
    bool refreshing{};
};

struct LevelBox {
    Position min, max;
};

struct CubeLevel {
    bool active{};
    Cell centre{};
    std::unordered_map<Cell, CubeSlot, CellHash> slots;
    std::deque<Cell> todo;
    size_t wanted{};
    size_t shown{};
    size_t held{};
    size_t settled{};
    std::optional<LevelBox> box;
    size_t builds{};
    double buildMs{};
    size_t faces{};
};

struct FarCubes {
    int reach{192};
    std::array<CubeLevel, CubeLevelCount> levels;
    std::shared_ptr<Mailbox<CubeColumn>> finished;
    std::vector<CubeKey> ready;
    size_t flying{};
    size_t missing{};
    size_t pendingRefresh{};
    bool whole{};
    uint64_t tickets{};
    uint64_t epoch{};
    uint32_t ids{};
    std::array<size_t, FarDataLevels> shownByData{};
};

struct CubeDelta {
    std::vector<CubeChunk> added;
    std::vector<uint32_t> removed;
};

void advanceCubes(FarCubes& far, Nature& nature, const geometry::TangentAnchor& anchor, uint64_t epoch,
                  Position eye, double clearance, double speed, CubeDelta& delta);
void resetCubes(FarCubes& far, uint64_t newEpoch, CubeDelta& delta);
void invalidateCubes(FarCubes& far, std::span<const TerrainRegion> regions);

} // namespace derivean
