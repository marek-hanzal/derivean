#pragma once

#include "water/fn/Waves.hpp"
#include "water/type/Water.hpp"

#include <vector>

namespace derivean::sim {
struct SpherePlanet;
struct TangentAnchor;
}

namespace derivean {

// Injects a radial wave impulse (splash, landslide, earthquake, volcanic eruption) into the active
// wave field, evicting the oldest packet when at MaxWaveImpulses. Affects both oceans and lakes.
void pushWaveImpulse(
    std::vector<sim::WaveImpulse>& impulses,
    Position origin,
    double waveTime,
    double energyJoules,
    sim::WaveImpulseKind kind);

// Advances authoritative coastal wave-shore interaction around the player:
// - Injects bounded 1/8 m voxel swash water where rising wave crests surge onto loaded beach voxels
//   (which then flows back down slopes, fills player-dug trenches, infiltrates porous sand, and evaporates).
// - Spawns varied-size 3D voxel foam cubes (WaterFoam) along breaking surf and steep wind whitecaps.
void stepCoastalWaves(
    WaterState& water,
    const VoxelWorld& world,
    const sim::WaveField& field,
    Position eye,
    uint64_t& cursor,
    const sim::SpherePlanet* planet = nullptr,
    const sim::TangentAnchor* anchor = nullptr,
    const sim::WaterFlowGrid* flow = nullptr);

} // namespace derivean
