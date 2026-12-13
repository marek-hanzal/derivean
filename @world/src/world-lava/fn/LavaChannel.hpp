#pragma once

#include "world-terrain/schema/TerrainRift.hpp"

#include <span>

namespace derivean::world {

struct Terrain;
struct WorldGrid;

// Capacity includes the widening below the low lip, up to that lip at the centre.
[[nodiscard]] double lavaChannelVolumeCubicMeters(const TerrainRift& rift, double fillMeters) noexcept;
[[nodiscard]] double lavaChannelCapacityMeters(const TerrainRift& rift) noexcept;
[[nodiscard]] double lavaChannelAreaSquareMeters(const TerrainRift& rift) noexcept;
[[nodiscard]] double lavaChannelFillMeters(const TerrainRift& rift, double volumeCubicMeters) noexcept;

// Accumulate the volume of the added rock in its actual angular owners.
[[nodiscard]] bool addLavaChannelVolumes(const Terrain& terrain, const WorldGrid& grid,
                                         std::span<double> volumesCubicMeters);

} // namespace derivean::world
