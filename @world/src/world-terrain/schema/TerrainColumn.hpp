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
    // Volume per reference area. Count the sheet and exposed channel
    // (including a new roof) from the top, skipping empty space. Below
    // an inherited lip count infill separately, down from the floor.
    // On closure keep floor and ceiling equal at the underside of that lip.
    double surfaceLavaThicknessMeters{};
    double undercutLavaThicknessMeters{};
};

} // namespace derivean::world
