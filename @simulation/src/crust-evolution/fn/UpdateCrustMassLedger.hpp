#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] inline bool areCrustInputColumnsValid(const CrustPlanetState& crustState) noexcept {
    const auto& ledger = crustState.massLedger;
    if (!std::isfinite(ledger.initialTotalSilicateMassKilograms) || ledger.initialTotalSilicateMassKilograms <= 0.0 ||
        !std::isfinite(ledger.currentMantleMassKilograms) || ledger.currentMantleMassKilograms < 0.0) {
        return false;
    }
    for (const auto& cell : crustState.cells) {
        if (!std::isfinite(cell.oceanicBasaltMassPerSquareMeter) || cell.oceanicBasaltMassPerSquareMeter < 0.0 ||
            !std::isfinite(cell.continentalFelsicMassPerSquareMeter) ||
            cell.continentalFelsicMassPerSquareMeter < 0.0 || !std::isfinite(cell.sedimentMassPerSquareMeter) ||
            cell.sedimentMassPerSquareMeter < 0.0 || !std::isfinite(cell.lithosphereAgeSeconds) ||
            cell.lithosphereAgeSeconds < 0.0 || !std::isfinite(cell.plateThermalAgeSeconds) ||
            cell.plateThermalAgeSeconds < 0.0) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool updateCrustMassLedger(CrustPlanetState& crustState, double previousTotalMass,
                                                double stepBasaltAdded, double stepBasaltRecycled,
                                                double stepContinentalAdded, double stepContinentalRecycled,
                                                double stepSedimentRecycled) noexcept {
    auto& ledger = crustState.massLedger;
    ledger.cumulativeMantleToBasaltMassKilograms += stepBasaltAdded;
    ledger.cumulativeBasaltToMantleRecycledMassKilograms += stepBasaltRecycled;
    ledger.cumulativeMantleToContinentalMassKilograms += stepContinentalAdded;
    ledger.cumulativeContinentalToMantleRecycledMassKilograms += stepContinentalRecycled;
    ledger.cumulativeSedimentToMantleRecycledMassKilograms += stepSedimentRecycled;
    ledger.currentMantleMassKilograms += (stepBasaltRecycled + stepContinentalRecycled + stepSedimentRecycled) -
                                         (stepBasaltAdded + stepContinentalAdded);

    const double newTotalCrustMass = ledger.totalOceanicBasaltMassKilograms +
                                     ledger.totalContinentalFelsicMassKilograms + ledger.totalSedimentMassKilograms;
    const double currentTotalMass = ledger.currentMantleMassKilograms + newTotalCrustMass;
    const double initialMass = ledger.initialTotalSilicateMassKilograms;
    if (!std::isfinite(initialMass) || initialMass <= 0.0 || !std::isfinite(currentTotalMass) ||
        !std::isfinite(ledger.currentMantleMassKilograms) || ledger.currentMantleMassKilograms < 0.0) {
        ledger.massBalanceWithinTolerance = false;
        return false;
    }
    const double stepRelativeResidual = std::abs(currentTotalMass - previousTotalMass) / initialMass;
    ledger.massBalanceResidualKilograms = currentTotalMass - initialMass;
    ledger.relativeMassBalanceResidual = ledger.massBalanceResidualKilograms / initialMass;
    ledger.maximumSubstepRelativeMassResidual =
        std::max(ledger.maximumSubstepRelativeMassResidual, stepRelativeResidual);
    ledger.accumulatedAbsoluteRelativeMassResidual += stepRelativeResidual;
    ledger.massBalanceWithinTolerance =
        std::abs(ledger.relativeMassBalanceResidual) <= crustMassBalanceRelativeTolerance &&
        stepRelativeResidual <= crustMassBalanceRelativeTolerance &&
        ledger.maximumSubstepRelativeMassResidual <= crustMassBalanceRelativeTolerance &&
        ledger.accumulatedAbsoluteRelativeMassResidual <= crustMassBalanceAccumulatedL1RelativeTolerance;
    return ledger.massBalanceWithinTolerance;
}

} // namespace derivean::simulation::crustEvolution
