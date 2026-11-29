#pragma once

#include "water/type/Water.hpp"

namespace derivean {

inline constexpr uint64_t WaterExchangeTicks = 30;

void addWater(WaterState& state, Cell point, int delta);
WaterBrick* brickAt(const WaterState& state, Cell tile);
void dropBrick(WaterState& state, Cell tile);
void tickWater(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env = {});
bool waterCellOrder(Cell a, Cell b);
void flowLaterally(WaterState& state, const VoxelWorld& world, std::span<const Cell> active);
void exchangeWaterAtSurface(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env);
void applyRainPonding(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env);
int poreCapacity(const MaterialInfo& soil);
void applyBackwater(WaterState& state, const VoxelWorld& world, std::span<const Cell> active);
void moveWaterParcels(WaterState& state, const VoxelWorld& world, double step,
                      const JoltRuntime* physics, double lowestMoving);

} // namespace derivean
