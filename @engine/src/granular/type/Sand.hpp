#pragma once

#include "particles/type/Particles.hpp"
#include "water/type/Water.hpp"

namespace derivean {

struct SandGrain {
    Position position;
    Position velocity;
    Material material{Material::Sand};   // primary constituent it settles back into
    uint8_t sixteenths{CoverSteps};      // 16 = full voxel; 1..15 = light 1/16 height-step parcel
    uint8_t moisture{};                  // pore water saturation [0..255] preserved through flight
    Material secondary{Material::Air};   // minority constituent in a mixed airborne parcel
    uint8_t secondarySteps{};            // sixteenths belonging to `secondary`
    uint8_t thermal{};                   // quantized surface thermal code [0..63] preserved for molten ejecta
};

struct SandState {
    std::vector<SandGrain> grains;
    std::vector<Cell> dirtyCoverChunks;  // chunks whose 1/16 SurfaceCover changed when light grains settled
    uint64_t deposited{}, escaped{};     // deposition events (a grain can settle again), and grains lost to the floor
};

void releaseSand(SandState& sand, VoxelWorld& world, std::vector<Cell>& changed);
void scatterSand(SandState& sand, std::span<const Cell> cells, Material material = Material::Sand);
void launchSandGrain(SandState& sand, Position position, Position velocity,
                     Material material = Material::Sand, uint8_t sixteenths = CoverSteps,
                     uint8_t moisture = 0, Material secondary = Material::Air, uint8_t secondarySteps = 0,
                     uint8_t thermal = 0);
// The appended removals start at the returned index, after this step’s deposits.
// Optional horizontal `wind` (m/s ENU) exerts aerodynamic drag on airborne grains (impact ejecta & blown dust).
size_t stepSand(SandState& sand, VoxelWorld& world, WaterState& water, double dt, std::vector<Cell>& landed,
              const JoltRuntime* physics = nullptr, double lowestMoving = 1e100, Position wind = {});
void projectSand(ParticleProjection& output, const SandState& sand, Bounds visible, Position origin);

} // namespace derivean
