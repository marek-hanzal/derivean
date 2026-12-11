#pragma once

namespace derivean::simulation::secularThermal {

struct CandidateThermalAggregation {
    double stepRadiogenicEnergyJoules = 0.0;
    double stepSolarAbsorbedEnergyJoules = 0.0;
    double stepRadiatedEnergyJoules = 0.0;
    double stepMantleAndSkinEnergyChangeJoules = 0.0;
    double candidateMantleAndSkinEnergyJoules = 0.0;
    double stepMeltFractionAreaSum = 0.0;
    double stepUpperMantleTemperatureAreaSum = 0.0;
    double stepSolidCrustTemperatureAreaSum = 0.0;
    double stepSolidCrustAreaSum = 0.0;
    bool solidLithosphereMaskChanged = false;
};

} // namespace derivean::simulation::secularThermal
