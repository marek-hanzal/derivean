#pragma once

namespace derivean::simulation::columnAtmosphere {

// Initial planetary volatile inventory budget subtracted from non-core mass before column silicate allocation so
// total planetary mass matches PlanetParameters::totalMassKilograms to machine precision.
struct InitialVolatileInventoryBudget {
    double totalWaterMassKilograms = 0.0;
    double totalCarbonDioxideMassKilograms = 0.0;
    double totalNitrogenMassKilograms = 0.0;
    double totalEvaporiteSaltMassKilograms = 0.0;

    [[nodiscard]] double totalVolatileMassKilograms() const noexcept {
        return totalWaterMassKilograms + totalCarbonDioxideMassKilograms + totalNitrogenMassKilograms +
               totalEvaporiteSaltMassKilograms;
    }
};

} // namespace derivean::simulation::columnAtmosphere
