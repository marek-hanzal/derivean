#pragma once

#include "initial-energy/schema/InitialEnergyField.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

[[nodiscard]] InitialEnergyField initialEnergyField(std::uint64_t seed);

// Sample a valid root at construction only. One signed count is 64 J/kg.
// Before mass balancing the field spans at most [-1024, 1024] counts.
[[nodiscard]] std::int32_t initialEnergyOffset(const InitialEnergyField& field, const world::WorldGrid& grid,
                                               const world::VolumeAddress& address);

} // namespace derivean::simulation::planet
