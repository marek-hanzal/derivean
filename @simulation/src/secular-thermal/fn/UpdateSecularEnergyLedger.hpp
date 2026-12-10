#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalEnergyLedger.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::secularThermal {

// Reconciles signed cumulative balance and L1 (no-cancellation) accumulated error against current total planet energy.
inline void finalizeSecularCumulativeLedger(SecularThermalEnergyLedger& ledger, double currentTotalEnergyJoules,
                                            bool captureInitialEnergy) noexcept {
    if (captureInitialEnergy) {
        ledger.initialTotalEnergyJoules = currentTotalEnergyJoules;
    }
    ledger.currentTotalEnergyJoules = currentTotalEnergyJoules;

    const double storedEnergyChangeJoules = ledger.currentTotalEnergyJoules - ledger.initialTotalEnergyJoules;
    const double netExternalInputJoules = ledger.cumulativeRadiogenicEnergyJoules +
                                          ledger.cumulativeSolarAbsorbedEnergyJoules -
                                          ledger.cumulativeRadiatedEnergyJoules;
    ledger.energyBalanceResidualJoules = storedEnergyChangeJoules - netExternalInputJoules;

    const bool inputsFinite = std::isfinite(ledger.initialTotalEnergyJoules) &&
                              std::isfinite(ledger.currentTotalEnergyJoules) &&
                              std::isfinite(ledger.cumulativeRadiogenicEnergyJoules) &&
                              std::isfinite(ledger.cumulativeSolarAbsorbedEnergyJoules) &&
                              std::isfinite(ledger.cumulativeRadiatedEnergyJoules) &&
                              std::isfinite(ledger.accumulatedAbsoluteSubstepEnergyResidualJoules) &&
                              std::isfinite(ledger.maximumSubstepAbsoluteEnergyResidualJoules) &&
                              std::isfinite(ledger.maximumSubstepRelativeEnergyResidual);
    if (!inputsFinite) {
        ledger.relativeEnergyBalanceResidual = std::numeric_limits<double>::quiet_NaN();
        ledger.accumulatedAbsoluteRelativeEnergyResidual = std::numeric_limits<double>::quiet_NaN();
        ledger.energyBalanceWithinTolerance = false;
        return;
    }

    const double energyScaleJoules = std::max({
        std::abs(ledger.initialTotalEnergyJoules),
        std::abs(ledger.cumulativeRadiatedEnergyJoules),
        std::abs(ledger.cumulativeRadiogenicEnergyJoules),
        std::abs(ledger.cumulativeSolarAbsorbedEnergyJoules),
        1.0,
    });
    ledger.relativeEnergyBalanceResidual = ledger.energyBalanceResidualJoules / energyScaleJoules;
    ledger.accumulatedAbsoluteRelativeEnergyResidual =
        ledger.accumulatedAbsoluteSubstepEnergyResidualJoules / energyScaleJoules;
    ledger.energyBalanceWithinTolerance =
        std::isfinite(ledger.energyBalanceResidualJoules) && std::isfinite(ledger.relativeEnergyBalanceResidual) &&
        std::isfinite(ledger.accumulatedAbsoluteRelativeEnergyResidual) &&
        ledger.accumulatedAbsoluteSubstepEnergyResidualJoules >= 0.0 &&
        ledger.maximumSubstepAbsoluteEnergyResidualJoules >= 0.0 &&
        ledger.maximumSubstepRelativeEnergyResidual >= 0.0 && ledger.allSubstepsWithinEnergyTolerance &&
        std::abs(ledger.relativeEnergyBalanceResidual) <= secularEnergyBalanceRelativeTolerance &&
        ledger.accumulatedAbsoluteRelativeEnergyResidual <= secularEnergyBalanceRelativeTolerance;
}

// Advances a candidate SecularThermalEnergyLedger for one substep without mutating the caller's state.
// Measures conservation directly from the independent stored-state energy change across cells and core
// against the step's external boundary fluxes, tracking per-step, worst-step, and L1 (no-cancellation) error.
[[nodiscard]] inline bool tryAdvanceSecularSubstepLedger(
    const SecularThermalEnergyLedger& currentLedger, double candidateTotalStoredEnergyJoules,
    double stepStoredEnergyChangeJoules, double stepRadiogenicEnergyJoules, double stepSolarAbsorbedEnergyJoules,
    double stepRadiatedEnergyJoules, double stepCoreTransferredEnergyJoules,
    SecularThermalEnergyLedger& nextLedgerOut) noexcept {
    if (!std::isfinite(currentLedger.initialTotalEnergyJoules) ||
        !std::isfinite(currentLedger.cumulativeRadiogenicEnergyJoules) ||
        !std::isfinite(currentLedger.cumulativeSolarAbsorbedEnergyJoules) ||
        !std::isfinite(currentLedger.cumulativeRadiatedEnergyJoules) ||
        !std::isfinite(currentLedger.cumulativeCoreToMantleEnergyJoules) ||
        !std::isfinite(currentLedger.maximumSubstepAbsoluteEnergyResidualJoules) ||
        !std::isfinite(currentLedger.maximumSubstepRelativeEnergyResidual) ||
        !std::isfinite(currentLedger.accumulatedAbsoluteSubstepEnergyResidualJoules) ||
        currentLedger.maximumSubstepAbsoluteEnergyResidualJoules < 0.0 ||
        currentLedger.maximumSubstepRelativeEnergyResidual < 0.0 ||
        currentLedger.accumulatedAbsoluteSubstepEnergyResidualJoules < 0.0 ||
        !std::isfinite(candidateTotalStoredEnergyJoules) || !std::isfinite(stepStoredEnergyChangeJoules) ||
        !std::isfinite(stepRadiogenicEnergyJoules) || !std::isfinite(stepSolarAbsorbedEnergyJoules) ||
        !std::isfinite(stepRadiatedEnergyJoules) || !std::isfinite(stepCoreTransferredEnergyJoules)) {
        return false;
    }

    const double nextCumulativeRadiogenic = currentLedger.cumulativeRadiogenicEnergyJoules + stepRadiogenicEnergyJoules;
    const double nextCumulativeSolar =
        currentLedger.cumulativeSolarAbsorbedEnergyJoules + stepSolarAbsorbedEnergyJoules;
    const double nextCumulativeRadiated = currentLedger.cumulativeRadiatedEnergyJoules + stepRadiatedEnergyJoules;
    const double nextCumulativeCore =
        currentLedger.cumulativeCoreToMantleEnergyJoules + stepCoreTransferredEnergyJoules;

    const double stepNetExternalInputJoules =
        stepRadiogenicEnergyJoules + stepSolarAbsorbedEnergyJoules - stepRadiatedEnergyJoules;
    const double stepResidualJoules = stepStoredEnergyChangeJoules - stepNetExternalInputJoules;
    const double stepAbsoluteResidualJoules = std::abs(stepResidualJoules);

    const double stepThroughputScaleJoules = std::max({
        std::abs(stepRadiogenicEnergyJoules),
        std::abs(stepSolarAbsorbedEnergyJoules),
        std::abs(stepRadiatedEnergyJoules),
        std::abs(stepCoreTransferredEnergyJoules),
        std::abs(stepStoredEnergyChangeJoules),
        1.0,
    });
    // Report pure flux-relative residual without stored-energy dilution; accept a substep only if its residual
    // satisfies the relative throughput tolerance OR falls within the 2-ULP stored-energy FP64 rounding floor.
    const double stepRelativeResidual = stepResidualJoules / stepThroughputScaleJoules;
    const double stepAbsoluteRelativeResidual = std::abs(stepRelativeResidual);
    const double storedEnergyReferenceJoules =
        std::max(std::abs(candidateTotalStoredEnergyJoules), std::abs(currentLedger.initialTotalEnergyJoules));
    const double stepAllowableResidualJoules =
        std::max(secularEnergyBalanceRelativeTolerance * stepThroughputScaleJoules,
                 secularSubstepStoredEnergyRoundingTolerance * storedEnergyReferenceJoules);

    const double nextAccumulatedAbsoluteResidual =
        currentLedger.accumulatedAbsoluteSubstepEnergyResidualJoules + stepAbsoluteResidualJoules;
    const double nextMaximumAbsoluteResidual =
        std::max(currentLedger.maximumSubstepAbsoluteEnergyResidualJoules, stepAbsoluteResidualJoules);
    const double nextMaximumRelativeResidual =
        std::max(currentLedger.maximumSubstepRelativeEnergyResidual, stepAbsoluteRelativeResidual);

    if (!std::isfinite(nextCumulativeRadiogenic) || !std::isfinite(nextCumulativeSolar) ||
        !std::isfinite(nextCumulativeRadiated) || !std::isfinite(nextCumulativeCore) ||
        !std::isfinite(stepResidualJoules) || !std::isfinite(stepRelativeResidual) ||
        !std::isfinite(stepAllowableResidualJoules) || !std::isfinite(nextAccumulatedAbsoluteResidual) ||
        !std::isfinite(nextMaximumAbsoluteResidual) || !std::isfinite(nextMaximumRelativeResidual)) {
        return false;
    }

    SecularThermalEnergyLedger candidateLedger = currentLedger;
    candidateLedger.cumulativeRadiogenicEnergyJoules = nextCumulativeRadiogenic;
    candidateLedger.cumulativeSolarAbsorbedEnergyJoules = nextCumulativeSolar;
    candidateLedger.cumulativeRadiatedEnergyJoules = nextCumulativeRadiated;
    candidateLedger.cumulativeCoreToMantleEnergyJoules = nextCumulativeCore;
    candidateLedger.lastSubstepEnergyResidualJoules = stepResidualJoules;
    candidateLedger.lastSubstepRelativeEnergyResidual = stepRelativeResidual;
    candidateLedger.maximumSubstepAbsoluteEnergyResidualJoules = nextMaximumAbsoluteResidual;
    candidateLedger.maximumSubstepRelativeEnergyResidual = nextMaximumRelativeResidual;
    candidateLedger.accumulatedAbsoluteSubstepEnergyResidualJoules = nextAccumulatedAbsoluteResidual;
    candidateLedger.allSubstepsWithinEnergyTolerance =
        currentLedger.allSubstepsWithinEnergyTolerance && stepAbsoluteResidualJoules <= stepAllowableResidualJoules;
    finalizeSecularCumulativeLedger(candidateLedger, candidateTotalStoredEnergyJoules, false);
    if (!std::isfinite(candidateLedger.energyBalanceResidualJoules) ||
        !std::isfinite(candidateLedger.relativeEnergyBalanceResidual) ||
        !std::isfinite(candidateLedger.accumulatedAbsoluteRelativeEnergyResidual)) {
        return false;
    }

    nextLedgerOut = candidateLedger;
    return true;
}

} // namespace derivean::simulation::secularThermal
