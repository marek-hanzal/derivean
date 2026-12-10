#pragma once

namespace derivean::simulation::crustEvolution {

// Closed chemical silicate mass partitioning ledger within the fixed 4.01e24 kg Bulk Silicate Earth (BSE) shell
// (whose combined bulk-silicate enthalpy and radiogenic budget are conserved in SecularThermalEnergyLedger).
struct CrustMassLedger {
    double initialTotalSilicateMassKilograms = 0.0;
    double currentMantleMassKilograms = 0.0;
    double totalOceanicBasaltMassKilograms = 0.0;
    double totalContinentalFelsicMassKilograms = 0.0;
    double totalSedimentMassKilograms = 0.0;

    double cumulativeMantleToBasaltMassKilograms = 0.0;
    double cumulativeBasaltToMantleRecycledMassKilograms = 0.0;
    double cumulativeMantleToContinentalMassKilograms = 0.0;
    double cumulativeContinentalToMantleRecycledMassKilograms = 0.0;
    double cumulativeSedimentToMantleRecycledMassKilograms = 0.0;

    double massBalanceResidualKilograms = 0.0;
    double relativeMassBalanceResidual = 0.0;
    double maximumSubstepRelativeMassResidual = 0.0;
    double accumulatedAbsoluteRelativeMassResidual = 0.0;
    bool massBalanceWithinTolerance = true;
};

} // namespace derivean::simulation::crustEvolution
