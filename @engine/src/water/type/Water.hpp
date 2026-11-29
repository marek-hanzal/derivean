#pragma once

#include "particles/type/Particles.hpp"
#include "voxel/type/Mesh.hpp"
#include "world/type/VoxelWorld.hpp"

#include <functional>
#include <optional>
#include <unordered_set>

namespace derivean {

class JoltRuntime;

inline constexpr int WaterUnits = 256;
inline constexpr double WaterTick = 1.0 / 30.0;

struct WaterParcel {
    Position position;
    Position velocity;
    int amount;
};

struct WaterFoam {
    Position position;
    Position velocity{};
    float size{0.08f};
    double life{0.27};
    double maxLife{0.27};
};

// The fixed ambient values also let standalone worlds supply uniform weather.
// Off by default so closed-box unit tests keep exact bulk+airborne+escaped conservation.
struct WaterEnvironment {
    bool active{};
    double temperatureC{15.0};
    double humidity{0.5};
    double windSpeed{3.0};
    double solarIrradiance{300.0}; // W/m² reaching the surface
    double pressurePa{101325.0};
    std::function<double(Cell)> evaporationAt; // outdoor water depth loss in m/s at a tile's representative surface
    double shortwaveTransmission{1.0};
    double rainRateMs{};                       // standalone uniform liquid rainfall rate in m/s
    std::function<double(Cell)> rainAt;        // optional spatially varying liquid rainfall rate in m/s
    std::optional<Cell> rainCenter;            // focus voxel for rainfall ponding (unset = all loaded chunks)
    int rainRadiusVoxels{64};                  // horizontal radius in voxels around rainCenter (~8 m)
    double rainSeaLevel{-1e9};                 // m; terrain tops at or below this sea surface do not pond rain
};

struct WaterBudget {
    // Infiltrated water is held in active or stashed pores and returns to bulk if displaced.
    uint64_t initial{}, bulk{}, airborne{}, escaped{}, infiltrated{}, evaporated{}, oceanInflow{}, rainInflow{}, stashed{};
};

// The water of one tile's cells, and which of them are awake. A cell that dries keeps its wake until
// the next tick has seen it, so a brick stays while it holds water or a wake.
struct WaterBrick {
    std::array<uint16_t, TerrainTile::CellCount> amount{};
    std::array<uint8_t, TerrainTile::CellCount> wetSinceExchange{}; // ticks since the preceding brick sample
    std::array<uint64_t, TerrainTile::CellCount / 64> awake{};
    int wet{};          // cells holding water
    bool listed{};      // its key is in WaterState::rousing
    uint64_t exchangedAt{};
};

struct WaterExchangeCredit {
    double evaporation{}, infiltration{}; // fractions of a water unit earned by a wet cell
};

struct WaterOrigin {
    std::array<double, 3> ecef;
    int amount{};
};

using WaterOrigins = std::unordered_map<Cell, std::vector<WaterOrigin>, CellHash>;

struct WaterState {
    std::unordered_map<Cell, WaterBrick, CellHash> bricks;   // by tile
    std::unordered_map<Cell, size_t, CellHash> chunks;       // chunk: its bricks that hold water
    std::vector<Cell> rousing;                               // bricks woken since the last tick, each key once
    std::unordered_set<Cell, CellHash> meshDirty;
    // Per-cell original ECEF sub-records retained across silent reanchors until `addWater` actually mutates
    // that cell (preserving coalesced 80+100 cells while invalidating 180->0->180 drain/refill; DREV-012).
    WaterOrigins origins;
    WaterOrigins poreOrigins;
    std::unordered_map<Cell, WaterExchangeCredit, CellHash> exchangeCredit;
    std::unordered_map<Cell, double, CellHash> rainCredit; // fractional water unit earned by sky-open columns (x, 0, z)
    std::unordered_map<Cell, int, CellHash> poreWater; // occupied water units by porous terrain voxel
    std::unordered_set<Cell, CellHash> pendingPoreRelease;
    // What brick lookups found; addWater and dropBrick forget the keys they change. Even a const lookup
    // writes it, so the water is read on the game thread only.
    mutable CellCache<WaterBrick> found;

    std::vector<WaterParcel> parcels;
    std::vector<WaterFoam> foam;
    WaterBudget budget;
    double accumulator{};
    uint64_t ticks{};
};

int waterAt(const WaterState& state, Cell point);
bool exposedWaterTop(const WaterState& state, const VoxelWorld& world, Cell point, int amount);
// Every cell that holds water, brick by brick.
template<typename Visit>
void forEachWater(const WaterState& state, Visit&& visit) {
    for (const auto& [tile, brick] : state.bricks) {
        if (!brick.wet) continue;
        const Cell origin = tile * VoxelsPerMeter;
        for (int i = 0; i < TerrainTile::CellCount; ++i)
            if (brick.amount[size_t(i)])
                visit(origin + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), i / VoxelsPerMeter % VoxelsPerMeter}, int(brick.amount[size_t(i)]));
    }
}
void seedWater(WaterState& state, const VoxelWorld& world, Bounds area, int fill = WaterUnits);
int restoreWater(WaterState& state, Cell point, int amount);
void wakeWater(WaterState& state, Cell point);
void wakeWater(WaterState& state, std::span<const Cell> changed);
void reconcilePoreWater(WaterState& state, const VoxelWorld& world, Cell point);
double openWaterEvaporation(double temperatureC, double humidity, double windSpeed, double solarIrradiance, double pressurePa);
bool displaceWater(WaterState& state, const VoxelWorld& world, Cell point);
void advanceWater(WaterState& state, const VoxelWorld& world, double step,
                  const JoltRuntime* physics = nullptr, double lowestMoving = 1e100,
                  const WaterEnvironment& env = {});
FaceMesh meshWater(const WaterState& state, const VoxelWorld& world, Cell chunk);
void projectWaterParticles(ParticleProjection& output, const WaterState& state, Bounds visible, Position origin);
std::optional<float> waterDepth(const WaterState& state, Position point);

} // namespace derivean
