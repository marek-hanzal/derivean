#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <array>

namespace derivean::simulation::transfer::detail {
struct RefinementFluxBasis {
    world::ExactMaterialFieldGeometry geometry;
    std::array<world::ExactPosition, 4> derivatives;
    std::array<world::ExactPosition, 4> cornerOffsets;
    std::array<world::ExactPosition, 3> centeredVolumeMoments;
    world::ExactPosition maximumArm;
};
} // namespace derivean::simulation::transfer::detail
