#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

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
            cell.sedimentMassPerSquareMeter < 0.0 || !std::isfinite(cell.crustColumnEnthalpyJoulesPerSquareMeter) ||
            cell.crustColumnEnthalpyJoulesPerSquareMeter < 0.0 ||
            !std::isfinite(cell.oceanicBasaltRadiogenicMassPerSquareMeter) ||
            cell.oceanicBasaltRadiogenicMassPerSquareMeter < 0.0 ||
            !std::isfinite(cell.continentalFelsicRadiogenicMassPerSquareMeter) ||
            cell.continentalFelsicRadiogenicMassPerSquareMeter < 0.0 ||
            !std::isfinite(cell.sedimentRadiogenicMassPerSquareMeter) ||
            cell.sedimentRadiogenicMassPerSquareMeter < 0.0 || !std::isfinite(cell.crustRadiogenicMassPerSquareMeter) ||
            cell.crustRadiogenicMassPerSquareMeter < 0.0 || !std::isfinite(cell.lithosphereAgeSeconds) ||
            cell.lithosphereAgeSeconds < 0.0 || !std::isfinite(cell.plateThermalAgeSeconds) ||
            cell.plateThermalAgeSeconds < 0.0) {
            return false;
        }
        const double lithologyRadiogenicSum = cell.oceanicBasaltRadiogenicMassPerSquareMeter +
                                              cell.continentalFelsicRadiogenicMassPerSquareMeter +
                                              cell.sedimentRadiogenicMassPerSquareMeter;
        if (!std::isfinite(lithologyRadiogenicSum) ||
            std::abs(cell.crustRadiogenicMassPerSquareMeter - lithologyRadiogenicSum) >
                1.0e-12 * std::max(1.0, lithologyRadiogenicSum)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool updateCrustMassLedger(const sphere::VoronoiSphereGrid& grid, CrustPlanetState& crustState,
                                                const MantleCrustThermalCoupling* thermalCoupling,
                                                double previousTotalMass, double stepBasaltAdded,
                                                double stepBasaltRecycled, double stepContinentalAdded,
                                                double stepContinentalRecycled, double stepSedimentRecycled) noexcept {
    auto& ledger = crustState.massLedger;
    ledger.cumulativeMantleToBasaltMassKilograms += stepBasaltAdded;
    ledger.cumulativeBasaltToMantleRecycledMassKilograms += stepBasaltRecycled;
    ledger.cumulativeMantleToContinentalMassKilograms += stepContinentalAdded;
    ledger.cumulativeContinentalToMantleRecycledMassKilograms += stepContinentalRecycled;
    ledger.cumulativeSedimentToMantleRecycledMassKilograms += stepSedimentRecycled;

    double totalCrustRadiogenicKilograms = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        totalCrustRadiogenicKilograms +=
            crustState.cells[cellIndex].crustRadiogenicMassPerSquareMeter * grid.cellAreasSquareMeters[cellIndex];
    }
    ledger.totalCrustRadiogenicMassKilograms = totalCrustRadiogenicKilograms;

    double radiogenicRelativeResidual = 0.0;
    if (thermalCoupling != nullptr) {
        // A fresh sum of thousands of positive columns is differenced against
        // the previous step. Carry rounding into the next addend (Higham 1993,
        // docs/credits.md) before the ledger accumulates absolute differences.
        double integratedMantleMass = 0.0;
        double roundingKilograms = 0.0;
        double integratedMantleRadiogenic = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const double columnKilograms = (thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex] +
                                            thermalCoupling->lowerMantleColumnMassKilogramsPerSquareMeter) *
                                           area;
            const double correctedKilograms = columnKilograms - roundingKilograms;
            const double nextKilograms = integratedMantleMass + correctedKilograms;
            roundingKilograms = (nextKilograms - integratedMantleMass) - correctedKilograms;
            integratedMantleMass = nextKilograms;
            integratedMantleRadiogenic += (thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] +
                                           thermalCoupling->lowerMantleRadiogenicMassesPerSquareMeter[cellIndex]) *
                                          area;
        }
        ledger.currentMantleMassKilograms = integratedMantleMass;
        const double totalRadiogenic = integratedMantleRadiogenic + totalCrustRadiogenicKilograms;
        radiogenicRelativeResidual = ledger.initialTotalSilicateMassKilograms > 0.0
                                         ? (totalRadiogenic - ledger.initialTotalSilicateMassKilograms) /
                                               ledger.initialTotalSilicateMassKilograms
                                         : 0.0;
    } else {
        ledger.currentMantleMassKilograms += (stepBasaltRecycled + stepContinentalRecycled + stepSedimentRecycled) -
                                             (stepBasaltAdded + stepContinentalAdded);
    }
    ledger.relativeRadiogenicBalanceResidual = radiogenicRelativeResidual;

    const double newTotalCrustMass = ledger.totalOceanicBasaltMassKilograms +
                                     ledger.totalContinentalFelsicMassKilograms + ledger.totalSedimentMassKilograms;
    const double currentTotalMass = ledger.currentMantleMassKilograms + newTotalCrustMass;
    const double initialMass = ledger.initialTotalSilicateMassKilograms;
    if (!std::isfinite(initialMass) || initialMass <= 0.0 || !std::isfinite(currentTotalMass) ||
        !std::isfinite(ledger.currentMantleMassKilograms) || ledger.currentMantleMassKilograms < 0.0 ||
        !std::isfinite(radiogenicRelativeResidual)) {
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
        ledger.accumulatedAbsoluteRelativeMassResidual <= crustMassBalanceAccumulatedL1RelativeTolerance &&
        std::abs(radiogenicRelativeResidual) <= crustMassBalanceRelativeTolerance;
    return ledger.massBalanceWithinTolerance;
}

} // namespace derivean::simulation::crustEvolution
