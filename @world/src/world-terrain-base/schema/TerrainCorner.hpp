#pragma once

#include <array>
#include <cstdint>

namespace derivean::world {

// Differences from the first incident cell keep constant fields exact.
// A cube corner has three incidents. Its fourth slot repeats the first with zero weight.
struct TerrainCorner {
    std::array<std::uint16_t, 4> incidentCells{};
    std::array<double, 3> differenceWeights{};
};

} // namespace derivean::world
