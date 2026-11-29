#pragma once

#include "particles/type/Particles.hpp"
#include "water/type/Water.hpp"

namespace derivean {

struct SandGrain {
    Position position;
    Position velocity;
    Material material{Material::Sand};   // what it settles back into
};

struct SandState {
    std::vector<SandGrain> grains;
    uint64_t deposited{}, escaped{}; // deposition events (a grain can settle again), and grains lost to the floor
};

void releaseSand(SandState& sand, VoxelWorld& world, std::vector<Cell>& changed);
void scatterSand(SandState& sand, std::span<const Cell> cells, Material material = Material::Sand);
void launchSandGrain(SandState& sand, Position position, Position velocity, Material material = Material::Sand);
// The appended removals start at the returned index, after this step’s deposits.
// Optional horizontal `wind` (m/s ENU) exerts aerodynamic drag on airborne grains (impact ejecta & blown dust).
size_t stepSand(SandState& sand, VoxelWorld& world, WaterState& water, double dt, std::vector<Cell>& landed,
              const JoltRuntime* physics = nullptr, double lowestMoving = 1e100, Position wind = {});
void projectSand(ParticleProjection& output, const SandState& sand, Bounds visible, Position origin);

} // namespace derivean
