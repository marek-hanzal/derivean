#pragma once

namespace derivean::simulation::settlingEnthalpy {

struct SettlingInventory {
    double dispersedMassKilograms = 0.0;
    double carrierMassKilograms = 0.0;
    double meanDispersedRadiusMeters = 0.0;
    double gravitationalEnergyJoules = 0.0;
    double thermalEnthalpyJoules = 0.0;
    double depositedHeatJoules = 0.0;
};

} // namespace derivean::simulation::settlingEnthalpy
