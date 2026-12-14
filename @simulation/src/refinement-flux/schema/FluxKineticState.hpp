#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <array>

namespace derivean::simulation::transfer::detail {
// Temporary exact integrals and corner traces at one settlement boundary.
struct FluxKineticState {
    world::ExactMaterialFieldNumber mass{};
    world::ExactPosition momentum{};
    std::array<world::ExactMaterialFieldNumber, 4> densities{};
    std::array<world::ExactPosition, 4> momentumDensities{};
};
} // namespace derivean::simulation::transfer::detail
