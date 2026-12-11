#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyCrustRootDelamination.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustEvolution {

bool applyCrustLocalProcessesAndFinalize(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, const CrustTransportDeltas& transportDeltas,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling, CrustSubcycleRates& subcycleRates,
    CrustStepRateAccumulators& stepAccumulators) {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const bool coupled = thermalCoupling != nullptr;
    const double clampedElapsedEndSeconds = std::max(0.0, elapsedEndSeconds);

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
        if (!std::isfinite(newBasaltKilograms) || !std::isfinite(newContinentalKilograms) ||
            !std::isfinite(newSedimentKilograms) || newBasaltKilograms < -1.0e-6 || newContinentalKilograms < -1.0e-6 ||
            newSedimentKilograms < -1.0e-6) {
            return false;
        }
        newBasaltKilograms = std::max(0.0, newBasaltKilograms);
        newContinentalKilograms = std::max(0.0, newContinentalKilograms);
        const double clampedSedimentKilograms = std::max(0.0, newSedimentKilograms);

        double newCrustEnthalpyJoules = 0.0;
        double newBasaltRadiogenicKilograms = 0.0;
        double newContinentalRadiogenicKilograms = 0.0;
        double newSedimentRadiogenicKilograms = 0.0;
        double newUpperMantleMassKilograms = 0.0;
        double newUpperMantleEnthalpyJoules = 0.0;
        double newUpperMantleRadiogenicKilograms = 0.0;
        double upperSpecificEnthalpyJoulesPerKilogram = 0.0;
        double upperSpecificRadiogenicRatio = 0.0;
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
            upperSpecificEnthalpyJoulesPerKilogram = transportDeltas.upperSpecificEnthalpyJoulesPerKilogram[cellIndex];
            upperSpecificRadiogenicRatio = transportDeltas.upperSpecificRadiogenicRatio[cellIndex];
        }

        // Mantle plume / hotspot decompression volcanism (Sleep 1990; Richards et al. 1989; Crisp 1984):
        // fresh basalt enters bulk rock age at 0, while underlying plateThermalAgeSeconds stays un-rejuvenated.
        const auto& thermal = thermalCells[cellIndex];
        double plumeBasaltKilograms = 0.0;
        const double currentBasaltThicknessMeters =
            (newBasaltKilograms * inverseArea) / oceanicBasaltDensityKilogramsPerCubicMeter;
        if (plateState.cells[cellIndex].plateIdentifier != 0U && thermal.mantleUpwellingVelocityMetersPerSecond > 0.0 &&
            thermal.mantlePotentialTemperatureKelvin >
                meanMantlePotentialTemperatureKelvin + hotspotPlumeExcessTemperatureOnsetKelvin &&
            thermal.mantlePotentialTemperatureKelvin > decompressionMeltOnsetPotentialTemperatureKelvin &&
            currentBasaltThicknessMeters < hotspotBasalticPlateauCeilingMeters) {
            const double lidSuppression =
                std::clamp(1.0 - currentBasaltThicknessMeters / hotspotBasalticPlateauCeilingMeters, 0.0, 1.0);
            const double thermalDrive =
                (thermal.mantlePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin) /
                (modernMidOceanRidgePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin);
            const double requestedMass = oceanicBasaltDensityKilogramsPerCubicMeter *
                                         hotspotVolcanicMeltExtractionEfficiency *
                                         thermal.mantleUpwellingVelocityMetersPerSecond * thermalDrive *
                                         lidSuppression * cellArea * subcycleDeltaSeconds;
            const double ceilingRoomMass = (hotspotBasalticPlateauCeilingMeters - currentBasaltThicknessMeters) *
                                           oceanicBasaltDensityKilogramsPerCubicMeter * cellArea;
            const double localUpperLimit =
                coupled ? std::max(0.0, 0.5 * newUpperMantleMassKilograms) : availableMantleMassKilograms;
            plumeBasaltKilograms = std::min({std::max(0.0, availableMantleMassKilograms), localUpperLimit,
                                             ceilingRoomMass, std::max(0.0, requestedMass)});
            newBasaltKilograms += plumeBasaltKilograms;
            subcycleRates.mantleToBasaltDeltaKilograms += plumeBasaltKilograms;
            availableMantleMassKilograms -= plumeBasaltKilograms;
            if (coupled && plumeBasaltKilograms > 0.0) {
                const double plumeEnthalpyJoules = plumeBasaltKilograms * upperSpecificEnthalpyJoulesPerKilogram;
                const double requestedRadiogenicKilograms =
                    basaltMeltingRadiogenicEnrichmentFactor * plumeBasaltKilograms * upperSpecificRadiogenicRatio;
                const double plumeRadiogenicKilograms =
                    std::min(std::max(0.0, transportDeltas.remainingUpperRadiogenicBudgetKilograms[cellIndex]),
                             std::max(0.0, requestedRadiogenicKilograms));
                transportDeltas.remainingUpperRadiogenicBudgetKilograms[cellIndex] -= plumeRadiogenicKilograms;
                newUpperMantleMassKilograms -= plumeBasaltKilograms;
                newUpperMantleEnthalpyJoules -= plumeEnthalpyJoules;
                newUpperMantleRadiogenicKilograms -= plumeRadiogenicKilograms;
                newCrustEnthalpyJoules += plumeEnthalpyJoules;
                newBasaltRadiogenicKilograms += plumeRadiogenicKilograms;
            }
        }

        // Pressure-gated arclogite & deep lower-crustal root delamination (Green & Ringwood 1967; Kay & Kay 1993;
        // Lee & Anderson 2015; Rudnick & Gao 2003 Table 12). Vanishes identically at g = 0.
        if (surfaceGravityMetersPerSecondSquared > 0.0) {
            const double preDelaminationTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double currentAgeForDelamination =
                preDelaminationTotalKilograms > 0.0
                    ? std::clamp(newAgeMass / preDelaminationTotalKilograms, 0.0, clampedElapsedEndSeconds)
                    : 0.0;
            const double delaminatedMaficKilograms = applyPressureGatedDelamination(
                newBasaltKilograms, preDelaminationTotalKilograms, cellArea, inverseArea,
                surfaceGravityMetersPerSecondSquared, arclogiteTransitionPressurePascals, 0.35e9,
                maficArclogiteDelaminationTimescaleSeconds, subcycleDeltaSeconds, 1.0, coupled,
                upperSpecificEnthalpyJoulesPerKilogram, newCrustEnthalpyJoules, newBasaltRadiogenicKilograms,
                newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms,
                transportDeltas.slabCoolingDeltaJoules[cellIndex]);
            newBasaltKilograms -= delaminatedMaficKilograms;
            newAgeMass -= delaminatedMaficKilograms * currentAgeForDelamination;
            subcycleRates.basaltToMantleRecycledDeltaKilograms += delaminatedMaficKilograms;
            availableMantleMassKilograms += delaminatedMaficKilograms;

            const double postMaficTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double delaminatedDeepKilograms = applyPressureGatedDelamination(
                newContinentalKilograms, postMaficTotalKilograms, cellArea, inverseArea,
                surfaceGravityMetersPerSecondSquared, deepLowerCrustDelaminationPressurePascals, 0.25e9,
                deepLowerCrustDelaminationTimescaleSeconds, subcycleDeltaSeconds,
                deepLowerCrustDelaminationRadiogenicRetentionFraction, coupled, upperSpecificEnthalpyJoulesPerKilogram,
                newCrustEnthalpyJoules, newContinentalRadiogenicKilograms, newUpperMantleMassKilograms,
                newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms,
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
                if (newBasaltKilograms <= 0.0) {
                    newUpperMantleRadiogenicKilograms += newBasaltRadiogenicKilograms;
                    newBasaltRadiogenicKilograms = 0.0;
                }
                if (newContinentalKilograms <= 0.0) {
                    newUpperMantleRadiogenicKilograms += newContinentalRadiogenicKilograms;
                    newContinentalRadiogenicKilograms = 0.0;
                }
                if (clampedSedimentKilograms <= 0.0) {
                    newUpperMantleRadiogenicKilograms += newSedimentRadiogenicKilograms;
                    newSedimentRadiogenicKilograms = 0.0;
                }
            }
            if (!std::isfinite(newUpperMantleMassKilograms) || newUpperMantleMassKilograms <= 0.0 ||
                !std::isfinite(newUpperMantleEnthalpyJoules) || newUpperMantleEnthalpyJoules < 0.0 ||
                !std::isfinite(newUpperMantleRadiogenicKilograms) || newUpperMantleRadiogenicKilograms < -1.0e-6 ||
                !std::isfinite(newCrustEnthalpyJoules) || newCrustEnthalpyJoules < -1.0e-6 ||
                !std::isfinite(newBasaltRadiogenicKilograms) || newBasaltRadiogenicKilograms < -1.0e-6 ||
                !std::isfinite(newContinentalRadiogenicKilograms) || newContinentalRadiogenicKilograms < -1.0e-6 ||
                !std::isfinite(newSedimentRadiogenicKilograms) || newSedimentRadiogenicKilograms < -1.0e-6) {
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
        }

        if (hasSolidCrust) {
            const double meanAdvectedAge = std::max(0.0, newAgeMass / finalTotalKilograms);
            cell.lithosphereAgeSeconds =
                std::clamp(meanAdvectedAge + subcycleDeltaSeconds, 0.0, clampedElapsedEndSeconds);
            const double effectivePlateArea = cellArea + transportDeltas.plateThermalAreaDeltaSquareMeters[cellIndex];
            const double advectedPlateAge =
                effectivePlateArea > 1.0e-6 * cellArea
                    ? std::max(0.0, (cellArea * cell.plateThermalAgeSeconds +
                                     transportDeltas.plateThermalAgeAreaDeltaSquareMetersSeconds[cellIndex]) /
                                        effectivePlateArea)
                    : 0.0;
            cell.plateThermalAgeSeconds =
                std::clamp(advectedPlateAge + subcycleDeltaSeconds, 0.0, clampedElapsedEndSeconds);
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
