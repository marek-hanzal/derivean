#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustEvolution {

bool applyCrustLocalProcessesAndFinalize(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, const CrustTransportDeltas& transportDeltas,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators) {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const double clampedElapsedEndSeconds = std::max(0.0, elapsedEndSeconds);
    const double maficDelaminationFactor =
        1.0 - std::exp(-subcycleDeltaSeconds / maficArclogiteDelaminationTimescaleSeconds);
    const double deepDelaminationFactor =
        1.0 - std::exp(-subcycleDeltaSeconds / deepLowerCrustDelaminationTimescaleSeconds);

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

        // Mantle plume / hotspot decompression volcanism (Sleep 1990; Richards et al. 1989; Crisp 1984):
        // fresh basalt enters bulk rock age at 0, while underlying plateThermalAgeSeconds stays un-rejuvenated.
        const auto& thermal = thermalCells[cellIndex];
        double plumeBasalt = 0.0;
        const double currentBasaltThickness =
            (newBasaltKilograms * inverseArea) / oceanicBasaltDensityKilogramsPerCubicMeter;
        if (plateState.cells[cellIndex].plateIdentifier != 0U && thermal.mantleUpwellingVelocityMetersPerSecond > 0.0 &&
            thermal.mantlePotentialTemperatureKelvin >
                meanMantlePotentialTemperatureKelvin + hotspotPlumeExcessTemperatureOnsetKelvin &&
            thermal.mantlePotentialTemperatureKelvin > decompressionMeltOnsetPotentialTemperatureKelvin &&
            currentBasaltThickness < hotspotBasalticPlateauCeilingMeters) {
            const double lidSuppression =
                std::clamp(1.0 - currentBasaltThickness / hotspotBasalticPlateauCeilingMeters, 0.0, 1.0);
            const double thermalDrive =
                (thermal.mantlePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin) /
                (modernMidOceanRidgePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin);
            const double requestedMass = oceanicBasaltDensityKilogramsPerCubicMeter *
                                         hotspotVolcanicMeltExtractionEfficiency *
                                         thermal.mantleUpwellingVelocityMetersPerSecond * thermalDrive *
                                         lidSuppression * cellArea * subcycleDeltaSeconds;
            const double ceilingRoomMass = (hotspotBasalticPlateauCeilingMeters - currentBasaltThickness) *
                                           oceanicBasaltDensityKilogramsPerCubicMeter * cellArea;
            plumeBasalt =
                std::min({std::max(0.0, availableMantleMassKilograms), ceilingRoomMass, std::max(0.0, requestedMass)});
            newBasaltKilograms += plumeBasalt;
            subcycleRates.mantleToBasaltDeltaKilograms += plumeBasalt;
            availableMantleMassKilograms -= plumeBasalt;
        }

        // Pressure-gated arclogite & deep lower-crustal root delamination (Green & Ringwood 1967;
        // Kay & Kay 1993; Lee & Anderson 2015). Uses actual lithostatic base pressure P = columnMass * g so
        // delamination vanishes identically at g = 0 and removes dense mafic arclogite first above 1.0 GPa.
        if (surfaceGravityMetersPerSecondSquared > 0.0) {
            const double preDelaminationTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double currentAgeForDelamination =
                preDelaminationTotalKilograms > 0.0
                    ? std::clamp(newAgeMass / preDelaminationTotalKilograms, 0.0, clampedElapsedEndSeconds)
                    : 0.0;
            const double basePressurePascals =
                (preDelaminationTotalKilograms * inverseArea) * surfaceGravityMetersPerSecondSquared;
            if (basePressurePascals > arclogiteTransitionPressurePascals && newBasaltKilograms > 0.0) {
                const double excessPressure = basePressurePascals - arclogiteTransitionPressurePascals;
                const double excessColumnMassKilograms =
                    (excessPressure / surfaceGravityMetersPerSecondSquared) * cellArea;
                const double maficInArclogiteWindow = std::min(newBasaltKilograms, excessColumnMassKilograms);
                const double nonlinearMaficBoost = 1.0 + excessPressure / 0.35e9;
                const double nonlinearMaficFactor =
                    1.0 - std::exp(-(subcycleDeltaSeconds / maficArclogiteDelaminationTimescaleSeconds) *
                                   nonlinearMaficBoost);
                const double delaminatedMafic =
                    maficInArclogiteWindow * std::max(maficDelaminationFactor, nonlinearMaficFactor);
                newBasaltKilograms -= delaminatedMafic;
                newAgeMass -= delaminatedMafic * currentAgeForDelamination;
                subcycleRates.basaltToMantleRecycledDeltaKilograms += delaminatedMafic;
                availableMantleMassKilograms += delaminatedMafic;
            }
            const double postMaficTotalKilograms =
                newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double postMaficPressurePascals =
                (postMaficTotalKilograms * inverseArea) * surfaceGravityMetersPerSecondSquared;
            if (postMaficPressurePascals > deepLowerCrustDelaminationPressurePascals && newContinentalKilograms > 0.0) {
                const double excessPressure = postMaficPressurePascals - deepLowerCrustDelaminationPressurePascals;
                const double excessColumnMassKilograms =
                    (excessPressure / surfaceGravityMetersPerSecondSquared) * cellArea;
                const double nonlinearBoost = 1.0 + excessPressure / 0.4e9;
                const double nonlinearFactor =
                    1.0 -
                    std::exp(-(subcycleDeltaSeconds / deepLowerCrustDelaminationTimescaleSeconds) * nonlinearBoost);
                const double delaminatedDeep = std::min(newContinentalKilograms, excessColumnMassKilograms) *
                                               std::max(deepDelaminationFactor, nonlinearFactor);
                newContinentalKilograms -= delaminatedDeep;
                newAgeMass -= delaminatedDeep * currentAgeForDelamination;
                subcycleRates.continentalToMantleRecycledDeltaKilograms += delaminatedDeep;
                availableMantleMassKilograms += delaminatedDeep;
            }
        }

        const double finalTotalKilograms = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        if (!std::isfinite(finalTotalKilograms) || !std::isfinite(newAgeMass)) {
            return false;
        }
        cell.oceanicBasaltMassPerSquareMeter = newBasaltKilograms * inverseArea;
        cell.continentalFelsicMassPerSquareMeter = newContinentalKilograms * inverseArea;
        cell.sedimentMassPerSquareMeter = clampedSedimentKilograms * inverseArea;
        if (finalTotalKilograms > minimumCrustMassColumnKilogramsPerSquareMeter * cellArea) {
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
        stepAccumulators.cellHotspotAddedKilograms[cellIndex] += plumeBasalt;
        stepAccumulators.cellArcAddedKilograms[cellIndex] += transportDeltas.arcAddedKilograms[cellIndex];
        stepAccumulators.cellOrogenicContinentalDeltaKilograms[cellIndex] +=
            transportDeltas.orogenicContinentalDeltaKilograms[cellIndex];
    }

    return true;
}

} // namespace derivean::simulation::crustEvolution
