#pragma once

#include "mantle-convection/schema/MantleConvectionLedger.hpp"
#include "matter/schema/MaterialFields.hpp"

#include <vector>

namespace derivean::simulation::mantleConvection {

struct MantleConvectionResult {
    world::MaterialFields fields;
    std::vector<double> upperMantleEdgeVelocitiesMetersPerSecond;
    std::vector<double> upperMantleRadialVelocitiesMetersPerSecond;
    std::vector<double> upperMantleDynamicPressurePascals;
    std::vector<double> columnConvectiveHeatFluxWattsPerSquareMeter;
    std::vector<double> cellCreepingViscositiesPascalSeconds;
    MantleConvectionLedger ledger;
};

} // namespace derivean::simulation::mantleConvection
