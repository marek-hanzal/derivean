#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::columnTectonics {

// Compact AoS Green-Gauss gradients written in Cell Pass 1 so Edge Pass 2 fetches all five upwind gradients from
// two contiguous cache lines instead of five separate scattered Vector3Double arrays.
struct CellAdvectionGradients {
    core::Vector3Double basaltGradientPerMeter{};
    core::Vector3Double felsicGradientPerMeter{};
    core::Vector3Double keelGradientPerMeter{};
    core::Vector3Double fabricGradientPerMeter{};
    core::Vector3Double damageGradientPerMeter{};
};

} // namespace derivean::simulation::columnTectonics
