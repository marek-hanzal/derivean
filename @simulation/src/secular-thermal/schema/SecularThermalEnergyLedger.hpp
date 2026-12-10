#pragma once

namespace derivean::simulation::secularThermal {

struct SecularThermalEnergyLedger {
    double initialTotalEnergyJoules = 0.0;
    double currentTotalEnergyJoules = 0.0;
    double cumulativeRadiogenicEnergyJoules = 0.0;
    double cumulativeSolarAbsorbedEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeCoreToMantleEnergyJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
    double relativeEnergyBalanceResidual = 0.0;
    bool energyBalanceWithinTolerance = true;
};

} // namespace derivean::simulation::secularThermal
