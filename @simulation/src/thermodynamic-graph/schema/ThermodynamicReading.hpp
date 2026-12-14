#pragma once
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"

namespace derivean::simulation::thermal {
struct ThermodynamicReading {
    const std::shared_ptr<const world::MaterialFields> fields;
    const BeforeTransfer states;
};
} // namespace derivean::simulation::thermal
