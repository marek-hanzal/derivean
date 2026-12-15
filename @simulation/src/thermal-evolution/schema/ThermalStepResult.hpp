#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::thermalEvolution {

struct ThermalStepResult {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
    ThermalEnergyLedger ledger{};
};

} // namespace derivean::simulation::thermalEvolution
