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

    // Independent per-substep and L1 (no-cancellation) conservation diagnostics updated on every accepted substep.
    double lastSubstepEnergyResidualJoules = 0.0;
    double lastSubstepRelativeEnergyResidual = 0.0;
    double maximumSubstepAbsoluteEnergyResidualJoules = 0.0;
    double maximumSubstepRelativeEnergyResidual = 0.0;
    double accumulatedAbsoluteSubstepEnergyResidualJoules = 0.0;
    double accumulatedAbsoluteRelativeEnergyResidual = 0.0;

    bool allSubstepsWithinEnergyTolerance = true;
    bool energyBalanceWithinTolerance = true;
};

} // namespace derivean::simulation::secularThermal
