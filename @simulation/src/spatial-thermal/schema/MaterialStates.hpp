#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <memory>
#include <span>

namespace derivean::simulation::spatialThermal {
// Borrow the immutable point-ordered S04 column together with its actual S01 source.
struct MaterialStates {
    std::shared_ptr<const world::MaterialFields> fields;
    std::span<const thermodynamics::ThermodynamicState> states;
};
} // namespace derivean::simulation::spatialThermal
