#pragma once

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::crustalTectonics {

struct CrustalTectonicsResult {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
    TectonicSurfaceState surfaceState;
    TectonicsLedger ledger{};
};

} // namespace derivean::simulation::crustalTectonics
