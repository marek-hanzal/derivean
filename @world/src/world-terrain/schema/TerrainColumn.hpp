#pragma once

#include <cstdint>
#include <optional>

namespace derivean::world {

// Radial heights above the reference sphere. A positive gap separates
// the floor from the underside of an occupied roof.
struct TerrainColumn {
    double surfaceHeightMeters{};
    double floorHeightMeters{};
    double ceilingHeightMeters{};
    std::optional<std::uint32_t> faultMarkerIndex{};
};

} // namespace derivean::world
