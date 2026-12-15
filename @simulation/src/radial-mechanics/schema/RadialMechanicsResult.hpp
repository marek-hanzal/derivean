#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/schema/RadialMechanicsLedger.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::radialMechanics {

struct RadialMechanicsResult {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
    RadialMechanicsLedger ledger;
};

} // namespace derivean::simulation::radialMechanics
