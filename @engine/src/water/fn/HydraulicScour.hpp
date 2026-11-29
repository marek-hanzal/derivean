#pragma once

#include "granular/type/Sand.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "water/type/Water.hpp"
#include "world/type/VoxelWorld.hpp"

#include <span>
#include <unordered_map>
#include <vector>

namespace derivean {

// Tracks live hydraulic shear accumulation on loose granular banks adjacent to rushing voxel water.
struct HydroBreachState {
    std::unordered_map<Cell, float, CellHash> scourWork;
    uint64_t lastScourTick{};
    uint64_t scourCursor{};
};

// Returns true for unconsolidated Matter::Granular sediment voxels that rushing water can entrain as grains.
bool isErodibleBank(Material m);

// Relative hydraulic erodibility rate (s^-1 at full voxel fill).
float bankErodibility(Material m);

// Seeds finite live voxel water ONLY when a player excavation opens an air-connected path to an unroofed
// simulated lake, river, or sea surface (respecting solid dikes, ceilings, and unloaded chunk boundaries).
// Returns total water units injected (accounted in WaterBudget::freshwaterInflow or oceanInflow).
uint64_t coupleEditToWater(WaterState& water, const VoxelWorld& world,
                           const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor,
                           double tideHeight, std::span<const Cell> changed);

// Real-time hydraulic notch/bank erosion: actively flowing awake water scours adjacent loose granular voxels,
// converting them into moving granular particles in `sand` so total sediment mass is conserved.
size_t stepHydraulicScour(WaterState& water, VoxelWorld& world, SandState& sand,
                          HydroBreachState& hydro, double dt, std::vector<Cell>& eroded);

} // namespace derivean
