#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <array>

namespace derivean::world {
struct RefinementBalanceInput {
    MaterialVolume extent;
    ExactMaterialFieldGeometry geometry;
    std::array<ExactMaterialFieldNumber, 4> density{};
    ExactMaterialFieldNumber densityShift{};
    std::array<ExactMaterialFieldVector, 4> momentumDensity{};
    ExactMaterialFieldVector momentumDensityShift{};
};
} // namespace derivean::world
