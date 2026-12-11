#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustRootDelamination.hpp"
#include "crust-evolution/fn/ApplyCrustThermalRemelting.hpp"
#include "crust-evolution/fn/ApplyHotspotPlumeVolcanism.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustEvolution {

bool applyCrustLocalProcessesAndFinalize(const sphere::VoronoiSphereGrid& grid,
                                         std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                         const CrustTransportDeltas& transportDeltas,
                                         double surfaceGravityMetersPerSecondSquared, double subcycleDeltaSeconds,
                                         double elapsedEndSeconds, double& availableMantleMassKilograms,
                                         CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling,
                                         CrustSubcycleRates& subcycleRates,
                                         CrustStepRateAccumulators& stepAccumulators) {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const bool coupled = thermalCoupling != nullptr;
    const double clampedElapsedEndSeconds = std::max(0.0, elapsedEndSeconds);
    const auto isNonNegativeBudget = [](double value) noexcept {
        return std::isfinite(value) && value >= -1.0e-6;
    };

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = crustState.cells[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];

        const double oldBasaltKilograms = cell.oceanicBasaltMassPerSquareMeter * cellArea;
        const double oldContinentalKilograms = cell.continentalFelsicMassPerSquareMeter * cellArea;
        const double oldSedimentKilograms = cell.sedimentMassPerSquareMeter * cellArea;
        const double oldTotalKilograms = oldBasaltKilograms + oldContinentalKilograms + oldSedimentKilograms;
        double newAgeMass =
            oldTotalKilograms * cell.lithosphereAgeSeconds + transportDeltas.ageMassDeltaKilogramsSeconds[cellIndex];

        double newBasaltKilograms = oldBasaltKilograms + transportDeltas.basaltDeltaKilograms[cellIndex];
        double newContinentalKilograms = oldContinentalKilograms + transportDeltas.continentalDeltaKilograms[cellIndex];
        const double newSedimentKilograms = oldSedimentKilograms + transportDeltas.sedimentDeltaKilograms[cellIndex];
        if (!isNonNegativeBudget(newBasaltKilograms) || !isNonNegativeBudget(newContinentalKilograms) ||
            !isNonNegativeBudget(newSedimentKilograms)) {
            return false;
        }
        newBasaltKilograms = std::max(0.0, newBasaltKilograms);
        newContinentalKilograms = std::max(0.0, newContinentalKilograms);
        double clampedSedimentKilograms = std::max(0.0, newSedimentKilograms);

        double newCrustEnthalpyJoules = 0.0, newBasaltRadiogenicKilograms = 0.0,
               newContinentalRadiogenicKilograms = 0.0;
        double newSedimentRadiogenicKilograms = 0.0, newUpperMantleMassKilograms = 0.0;
        double newUpperMantleEnthalpyJoules = 0.0, newUpperMantleRadiogenicKilograms = 0.0;
        const double upperSpecificEnthalpyJoulesPerKilogram =
            coupled ? transportDeltas.upperSpecificEnthalpyJoulesPerKilogram[cellIndex] : 0.0;
        if (coupled) {
            newCrustEnthalpyJoules = cell.crustColumnEnthalpyJoulesPerSquareMeter * cellArea +
                                     transportDeltas.crustEnthalpyDeltaJoules[cellIndex];
            newBasaltRadiogenicKilograms = cell.oceanicBasaltRadiogenicMassPerSquareMeter * cellArea +
                                           transportDeltas.basaltRadiogenicDeltaKilograms[cellIndex];
            newContinentalRadiogenicKilograms = cell.continentalFelsicRadiogenicMassPerSquareMeter * cellArea +
                                                transportDeltas.continentalRadiogenicDeltaKilograms[cellIndex];
            newSedimentRadiogenicKilograms = cell.sedimentRadiogenicMassPerSquareMeter * cellArea +
                                             transportDeltas.sedimentRadiogenicDeltaKilograms[cellIndex];
            newUpperMantleMassKilograms =
                thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex] * cellArea +
                transportDeltas.upperMantleMassDeltaKilograms[cellIndex];
            newUpperMantleEnthalpyJoules =
                thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex] * cellArea +
                transportDeltas.upperMantleEnthalpyDeltaJoules[cellIndex];
            newUpperMantleRadiogenicKilograms =
                thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] * cellArea +
                transportDeltas.upperMantleRadiogenicDeltaKilograms[cellIndex];
        }

        const double postTransportTotalKilograms =
            newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        const bool hasPostTransportCrust =
            postTransportTotalKilograms > minimumCrustMassColumnKilogramsPerSquareMeter * cellArea;
        const double postTransportCrustTemperatureKelvin =
            !hasPostTransportCrust
                ? 0.0
                : (coupled ? computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
                                 postTransportTotalKilograms * inverseArea,
                                 std::max(0.0, newCrustEnthalpyJoules) * inverseArea, cell.crustMeanTemperatureKelvin)
                           : cell.crustMeanTemperatureKelvin);
        double preQuenchCoverWeight = 0.0;
        applyLocalSurfacePhaseExchange(
            thermalCells[cellIndex], hasPostTransportCrust, postTransportCrustTemperatureKelvin,
            surfaceGravityMetersPerSecondSquared, cellArea, inverseArea, subcycleDeltaSeconds, coupled,
            transportDeltas.remainingUpperRadiogenicBudgetKilograms[cellIndex], availableMantleMassKilograms,
            newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, newAgeMass, newCrustEnthalpyJoules,
            newBasaltRadiogenicKilograms, newContinentalRadiogenicKilograms, newSedimentRadiogenicKilograms,
            newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms,
            preQuenchCoverWeight, subcycleRates);

        const double effectivePlateArea = cellArea + transportDeltas.plateThermalAreaDeltaSquareMeters[cellIndex];
        const double advectedPlateAge =
            effectivePlateArea > 1.0e-6 * cellArea
                ? std::max(0.0, (cellArea * cell.plateThermalAgeSeconds +
                                 transportDeltas.plateThermalAgeAreaDeltaSquareMetersSeconds[cellIndex]) /
                                    effectivePlateArea)
                : 0.0;
        double postPhaseCoverWeight = 0.0, postHotspotCoverWeight = 0.0;
        const double postPhasePlateAge = computeUpdatedPlateThermalAgeSeconds(
            advectedPlateAge, newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, cellArea,
            inverseArea, preQuenchCoverWeight, postPhaseCoverWeight);

        const double plumeBasaltKilograms = applyHotspotPlumeVolcanism(
            thermalCells[cellIndex], postTransportCrustTemperatureKelvin, postPhasePlateAge,
            surfaceGravityMetersPerSecondSquared, cellArea, inverseArea, subcycleDeltaSeconds, coupled,
            transportDeltas.remainingUpperRadiogenicBudgetKilograms[cellIndex], availableMantleMassKilograms,
            newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, newCrustEnthalpyJoules,
            newBasaltRadiogenicKilograms, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
            newUpperMantleRadiogenicKilograms);
        subcycleRates.mantleToBasaltDeltaKilograms += plumeBasaltKilograms;
        const double finalPreAgingPlateAge = computeUpdatedPlateThermalAgeSeconds(
            postPhasePlateAge, newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, cellArea,
            inverseArea, postPhaseCoverWeight, postHotspotCoverWeight);

        // Pressure-gated arclogite & deep lower-crustal root delamination (Green & Ringwood 1967; Kay & Kay 1993;
        // Lee & Anderson 2015; Rudnick & Gao 2003 Table 12). Vanishes identically at g = 0.
        if (surfaceGravityMetersPerSecondSquared > 0.0) {
            const double preDelaminationTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double currentAgeForDelamination =
                preDelaminationTotalKilograms > 0.0
                    ? std::clamp(newAgeMass / preDelaminationTotalKilograms, 0.0, clampedElapsedEndSeconds)
                    : 0.0;
            double anatecticFelsicAddedKilograms = 0.0;
            const double delaminatedMaficKilograms = applyMaficRootAnatecticFelsicExtraction(
                newBasaltKilograms, preDelaminationTotalKilograms, cellArea, inverseArea,
                surfaceGravityMetersPerSecondSquared, postTransportCrustTemperatureKelvin, subcycleDeltaSeconds,
                coupled, upperSpecificEnthalpyJoulesPerKilogram, availableMantleMassKilograms, newContinentalKilograms,
                newCrustEnthalpyJoules, newBasaltRadiogenicKilograms, newContinentalRadiogenicKilograms,
                newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms,
                transportDeltas.slabCoolingDeltaJoules[cellIndex], anatecticFelsicAddedKilograms);
            const double restiteToMantleKilograms = delaminatedMaficKilograms - anatecticFelsicAddedKilograms;
            newBasaltKilograms -= delaminatedMaficKilograms;
            newAgeMass -= restiteToMantleKilograms * currentAgeForDelamination;
            // Only the dense mafic restite returns to the mantle; the juvenile anatectic felsic melt differentiates
            // strictly inside the crust and must not inflate directional crust<->mantle exchange totals.
            subcycleRates.basaltToMantleRecycledDeltaKilograms += restiteToMantleKilograms;

            // Felsic crust floats above dense mafic lower crust, so its base lithostatic pressure is set strictly by
            // sediment + felsic overburden rather than underlying basalt roots (Kay & Kay 1993; Lee & Anderson 2015).
            const double postMaficTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double felsicBaseOverburdenKilograms = newContinentalKilograms + clampedSedimentKilograms;
            const double delaminatedDeepKilograms = applyPressureGatedDelamination(
                newContinentalKilograms, felsicBaseOverburdenKilograms, postMaficTotalKilograms, cellArea, inverseArea,
                surfaceGravityMetersPerSecondSquared, deepLowerCrustDelaminationPressurePascals,
                deepLowerCrustExcessPressureScalePascals, deepLowerCrustDelaminationTimescaleSeconds,
                subcycleDeltaSeconds, deepLowerCrustDelaminationRadiogenicRetentionFraction, coupled,
                upperSpecificEnthalpyJoulesPerKilogram, newCrustEnthalpyJoules, newContinentalRadiogenicKilograms,
                newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms,
                transportDeltas.slabCoolingDeltaJoules[cellIndex]);
            newContinentalKilograms -= delaminatedDeepKilograms;
            newAgeMass -= delaminatedDeepKilograms * currentAgeForDelamination;
            subcycleRates.continentalToMantleRecycledDeltaKilograms += delaminatedDeepKilograms;
            availableMantleMassKilograms += delaminatedDeepKilograms;
        }

        const double finalTotalKilograms = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        if (!std::isfinite(finalTotalKilograms) || !std::isfinite(newAgeMass)) {
            return false;
        }
        cell.oceanicBasaltMassPerSquareMeter = newBasaltKilograms * inverseArea;
        cell.continentalFelsicMassPerSquareMeter = newContinentalKilograms * inverseArea;
        cell.sedimentMassPerSquareMeter = clampedSedimentKilograms * inverseArea;
        const bool hasSolidCrust = finalTotalKilograms > minimumCrustMassColumnKilogramsPerSquareMeter * cellArea;
        if (coupled) {
            if (!hasSolidCrust) {
                newUpperMantleEnthalpyJoules += newCrustEnthalpyJoules;
                newUpperMantleRadiogenicKilograms +=
                    newBasaltRadiogenicKilograms + newContinentalRadiogenicKilograms + newSedimentRadiogenicKilograms;
                newCrustEnthalpyJoules = 0.0;
                newBasaltRadiogenicKilograms = 0.0;
                newContinentalRadiogenicKilograms = 0.0;
                newSedimentRadiogenicKilograms = 0.0;
            } else {
                const auto reclaimEmptyRadiogenic = [&](double componentMass, double& componentRadiogenic) noexcept {
                    if (componentMass <= 0.0) {
                        newUpperMantleRadiogenicKilograms += componentRadiogenic;
                        componentRadiogenic = 0.0;
                    }
                };
                reclaimEmptyRadiogenic(newBasaltKilograms, newBasaltRadiogenicKilograms);
                reclaimEmptyRadiogenic(newContinentalKilograms, newContinentalRadiogenicKilograms);
                reclaimEmptyRadiogenic(clampedSedimentKilograms, newSedimentRadiogenicKilograms);
            }
            if (!std::isfinite(newUpperMantleMassKilograms) || newUpperMantleMassKilograms <= 0.0 ||
                !std::isfinite(newUpperMantleEnthalpyJoules) || newUpperMantleEnthalpyJoules < 0.0 ||
                !isNonNegativeBudget(newUpperMantleRadiogenicKilograms) ||
                !isNonNegativeBudget(newCrustEnthalpyJoules) || !isNonNegativeBudget(newBasaltRadiogenicKilograms) ||
                !isNonNegativeBudget(newContinentalRadiogenicKilograms) ||
                !isNonNegativeBudget(newSedimentRadiogenicKilograms)) {
                return false;
            }
            thermalCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex] =
                newUpperMantleMassKilograms * inverseArea;
            thermalCoupling->upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex] =
                newUpperMantleEnthalpyJoules * inverseArea;
            thermalCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] =
                std::max(0.0, newUpperMantleRadiogenicKilograms) * inverseArea;
            cell.crustColumnEnthalpyJoulesPerSquareMeter = std::max(0.0, newCrustEnthalpyJoules) * inverseArea;
            cell.oceanicBasaltRadiogenicMassPerSquareMeter = std::max(0.0, newBasaltRadiogenicKilograms) * inverseArea;
            cell.continentalFelsicRadiogenicMassPerSquareMeter =
                std::max(0.0, newContinentalRadiogenicKilograms) * inverseArea;
            cell.sedimentRadiogenicMassPerSquareMeter = std::max(0.0, newSedimentRadiogenicKilograms) * inverseArea;
            cell.crustMeanTemperatureKelvin =
                hasSolidCrust
                    ? computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(finalTotalKilograms * inverseArea,
                                                                           cell.crustColumnEnthalpyJoulesPerSquareMeter,
                                                                           postTransportCrustTemperatureKelvin)
                    : 0.0;
        } else if (!hasSolidCrust) {
            cell.crustMeanTemperatureKelvin = 0.0;
        }

        if (hasSolidCrust) {
            const double meanAdvectedAge = std::max(0.0, newAgeMass / finalTotalKilograms);
            cell.lithosphereAgeSeconds =
                std::clamp(meanAdvectedAge + subcycleDeltaSeconds, 0.0, clampedElapsedEndSeconds);
            cell.plateThermalAgeSeconds =
                std::clamp(finalPreAgingPlateAge + subcycleDeltaSeconds, 0.0, clampedElapsedEndSeconds);
        } else {
            cell.lithosphereAgeSeconds = 0.0;
            cell.plateThermalAgeSeconds = 0.0;
        }
        refreshDerivedCrustCellProperties(cell);
        stepAccumulators.cellHotspotAddedKilograms[cellIndex] += plumeBasaltKilograms;
        stepAccumulators.cellArcAddedKilograms[cellIndex] += transportDeltas.arcAddedKilograms[cellIndex];
        stepAccumulators.cellOrogenicContinentalDeltaKilograms[cellIndex] +=
            transportDeltas.orogenicContinentalDeltaKilograms[cellIndex];
        stepAccumulators.cellSlabCoolingJoules[cellIndex] += transportDeltas.slabCoolingDeltaJoules[cellIndex];
    }

    return true;
}

} // namespace derivean::simulation::crustEvolution
