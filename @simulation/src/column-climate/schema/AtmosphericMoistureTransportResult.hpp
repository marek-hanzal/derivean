#pragma once

#include <vector>

namespace derivean::simulation::columnClimate {

// Steady-state spherical atmospheric moisture advection-diffusion and orographic precipitation result (SI).
struct AtmosphericMoistureTransportResult {
    std::vector<double> columnPrecipitableWaterKilogramsPerSquareMeter;
    std::vector<double> grossPrecipitationRateKilogramsPerSquareMeterPerSecond;
    double totalEvaporationMassFluxKilogramsPerSecond = 0.0;
    double totalPrecipitationMassFluxKilogramsPerSecond = 0.0;
    double relativeMassConservationError = 0.0;
    bool hasActiveStomatalRecycling = false;
};

} // namespace derivean::simulation::columnClimate
