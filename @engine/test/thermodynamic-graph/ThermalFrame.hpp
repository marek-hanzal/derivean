#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"

namespace derivean::engine::test {
struct ThermalFrame {
    world::MatterView matter;
    simulation::thermal::ThermodynamicView readings;

    [[nodiscard]] const simulation::thermodynamics::ThermodynamicState* stateAt(
        const std::shared_ptr<const world::MaterialFields>& fields, std::size_t point) const {
        return matter && matter->fields == fields ? simulation::thermal::stateAt(readings, fields, point) : nullptr;
    }
};
} // namespace derivean::engine::test
