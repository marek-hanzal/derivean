#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <vector>

namespace derivean::simulation::surfaceFlow {

struct PlanetSurfaceFlowResult {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
    SurfaceFlowLedger ledger{};
};

} // namespace derivean::simulation::surfaceFlow
