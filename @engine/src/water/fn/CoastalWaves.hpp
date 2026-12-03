#pragma once

#include "water/fn/Waves.hpp"
#include "water/type/Water.hpp"

#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::geometry { struct TangentAnchor; }

namespace derivean::sim {
struct SphereWorld;
}

namespace derivean {

// Injects a radial wave impulse (splash, landslide, earthquake, volcanic eruption) into the active
// wave field, evicting the oldest packet when at MaxWaveImpulses. Affects both oceans and lakes.
void pushWaveImpulse(
    std::vector<water::WaveImpulse>& impulses,
    Position origin,
    double waveTime,
    double energyJoules,
    water::WaveImpulseKind kind);

// Advances authoritative coastal wave-shore interaction around the player:
// - Injects bounded 1/8 m voxel swash water where rising wave crests surge onto loaded beach voxels
//   (which then flows back down slopes, fills player-dug trenches, infiltrates porous sand, and evaporates).
// - Spawns varied-size 3D voxel foam cubes (WaterFoam) along breaking surf and steep wind whitecaps.
void stepCoastalWaves(
    WaterState& water,
    const VoxelWorld& world,
    const water::WaveField& field,
    Position eye,
    uint64_t& cursor,
    const planet::Planet* planet = nullptr,
    const geometry::TangentAnchor* anchor = nullptr,
    const water::WaterFlowGrid* flow = nullptr);

// Admit tsunami water at the loaded ocean boundary. Uses world calendar and wet
// paths, with a stable rolling scan of loaded columns and no observer coordinates.
void stepTsunamiCoast(WaterState& water, const VoxelWorld& world, const sim::SphereWorld& sphere,
                      const geometry::TangentAnchor& anchor, double calendarSeconds);

} // namespace derivean
