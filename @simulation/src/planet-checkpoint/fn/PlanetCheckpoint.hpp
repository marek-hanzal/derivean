#pragma once
#include "planet-checkpoint/schema/PlanetCheckpoint.hpp"
#include <filesystem>

namespace derivean::simulation::planet {
std::shared_ptr<const world::MaterialInventory> saveCheckpoint(const std::filesystem::path& path,
                                                               const PlanetState& state, std::uint64_t revision,
                                                               std::uint64_t completedTicks, std::size_t capacity = 6);
[[nodiscard]] PlanetCheckpoint loadCheckpoint(const std::filesystem::path& path, std::size_t residentBlocks);
} // namespace derivean::simulation::planet
