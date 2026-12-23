#pragma once

namespace derivean::simulation::columnHydrosphere {

// Conservative moisture-cycle transfer totals emitted by evaluateHydrologicClimateForcing.
struct HydrologicClimateForcingResult {
    double drainedCondensateBufferMassKilograms = 0.0;
    double evaporatedWaterMassKilograms = 0.0;
    double precipitatedWaterMassKilograms = 0.0;
    double boiledWaterMassKilograms = 0.0;
    bool boiledEntireInventoryToVapor = false;
};

} // namespace derivean::simulation::columnHydrosphere
