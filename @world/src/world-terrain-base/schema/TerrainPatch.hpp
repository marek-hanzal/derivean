#pragma once

#include <array>

namespace derivean::world {

// Signed volume change per unit area of the reference sphere, including the interior correction.
struct TerrainPatch {
    std::array<double, 4> cornerThicknessMeters{};
    double correctionMeters{};
};

} // namespace derivean::world
