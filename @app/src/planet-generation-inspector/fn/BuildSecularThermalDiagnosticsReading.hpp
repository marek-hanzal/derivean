#pragma once

#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::application {

[[nodiscard]] inline SecularThermalDiagnosticsReading buildSecularThermalDiagnosticsReading(
    const simulation::secularThermal::SecularThermalPlanetState& state, const glm::dvec3& probeUnitDirection,
    std::optional<std::size_t> prelocatedSecularCellIndex = std::nullopt) noexcept {
    double minimumSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    if (!state.cells.empty()) {
        minimumSurfaceTemperatureKelvin = state.cells.front().surfaceTemperatureKelvin;
        maximumSurfaceTemperatureKelvin = state.cells.front().surfaceTemperatureKelvin;
        for (const auto& cell : state.cells) {
            minimumSurfaceTemperatureKelvin = std::min(minimumSurfaceTemperatureKelvin, cell.surfaceTemperatureKelvin);
            maximumSurfaceTemperatureKelvin = std::max(maximumSurfaceTemperatureKelvin, cell.surfaceTemperatureKelvin);
        }
    }

    SecularThermalDiagnosticsReading reading{
        .meanMantlePotentialTemperatureKelvin = state.meanMantlePotentialTemperatureKelvin,
        .meanLowerMantlePotentialTemperatureKelvin = state.meanLowerMantlePotentialTemperatureKelvin,
        .mantlePotentialTemperatureContrastKelvin = state.mantlePotentialTemperatureContrastKelvin,
        .minimumSurfaceTemperatureKelvin = minimumSurfaceTemperatureKelvin,
        .meanSurfaceTemperatureKelvin = state.meanSurfaceTemperatureKelvin,
        .maximumSurfaceTemperatureKelvin = maximumSurfaceTemperatureKelvin,
        .meanGeothermalHeatFluxWattsPerSquareMeter = state.meanGeothermalHeatFluxWattsPerSquareMeter,
        .totalGeothermalPowerWatts = state.totalGeothermalPowerWatts,
        .meanMantleMeltFraction = state.meanMantleMeltFraction,
        .meanCrustTemperatureKelvin = state.meanCrustTemperatureKelvin,
        .meanMantleToCrustHeatFluxWattsPerSquareMeter = state.meanMantleToCrustHeatFluxWattsPerSquareMeter,
        .radiogenicPowerWatts = state.radiogenicPowerWatts,
        .mantleRadiogenicPowerWatts = state.mantleRadiogenicPowerWatts,
        .crustRadiogenicPowerWatts = state.crustRadiogenicPowerWatts,
        .radiogenicBalanceRelativeResidual = state.radiogenicBalanceRelativeResidual,
        .coreMantleBoundaryTemperatureKelvin = state.core.coreMantleBoundaryTemperatureKelvin,
        .coreMantleBoundaryTotalPowerWatts = state.core.coreMantleBoundaryTotalPowerWatts,
        .innerCoreRadiusMeters = state.core.innerCoreRadiusMeters,
        .solarConstantWattsPerSquareMeter = state.solarConstantWattsPerSquareMeter,
        .rootMeanSquareMantleSpeedMetersPerSecond = state.rootMeanSquareMantleSpeedMetersPerSecond,
        .maximumMantleSpeedMetersPerSecond = state.maximumMantleSpeedMetersPerSecond,
        .maximumMantleUpwellingVelocityMetersPerSecond = state.maximumMantleUpwellingVelocityMetersPerSecond,
        .maximumMantleDownwellingVelocityMetersPerSecond = state.maximumMantleDownwellingVelocityMetersPerSecond,
        .upwellingAreaFraction = state.upwellingAreaFraction,
        .activePlumeCount = state.activePlumeCount,
        .cumulativeRadiatedEnergyJoules = state.ledger.cumulativeRadiatedEnergyJoules,
        .cumulativeSolarAbsorbedEnergyJoules = state.ledger.cumulativeSolarAbsorbedEnergyJoules,
        .cumulativeRadiogenicEnergyJoules = state.ledger.cumulativeRadiogenicEnergyJoules,
        .storedEnergyLossJoules = state.ledger.initialTotalEnergyJoules - state.ledger.currentTotalEnergyJoules,
        .energyBalanceResidualJoules = state.ledger.energyBalanceResidualJoules,
        .relativeEnergyBalanceResidual = state.ledger.relativeEnergyBalanceResidual,
        .lastSubstepEnergyResidualJoules = state.ledger.lastSubstepEnergyResidualJoules,
        .lastSubstepRelativeEnergyResidual = state.ledger.lastSubstepRelativeEnergyResidual,
        .maximumSubstepAbsoluteEnergyResidualJoules = state.ledger.maximumSubstepAbsoluteEnergyResidualJoules,
        .maximumSubstepRelativeEnergyResidual = state.ledger.maximumSubstepRelativeEnergyResidual,
        .accumulatedAbsoluteSubstepEnergyResidualJoules = state.ledger.accumulatedAbsoluteSubstepEnergyResidualJoules,
        .accumulatedAbsoluteRelativeEnergyResidual = state.ledger.accumulatedAbsoluteRelativeEnergyResidual,
        .allSubstepsWithinEnergyTolerance = state.ledger.allSubstepsWithinEnergyTolerance,
        .energyBalanceWithinTolerance = state.ledger.energyBalanceWithinTolerance,
        .isMagmaOceanLockedUp = state.isMagmaOceanLockedUp,
        .magmaOceanLockupAgeYears = state.magmaOceanLockupAgeYears,
        .innerCoreNucleationAgeYears = state.innerCoreNucleationAgeYears,
        .completedSubstepCount = state.completedSubstepCount,
        .activePlateCount = state.tectonicPlates.activePlateCount,
        .rootMeanSquarePlateSpeedMetersPerSecond = state.tectonicPlates.rootMeanSquarePlateSpeedMetersPerSecond,
        .maximumPlateSpeedMetersPerSecond = state.tectonicPlates.maximumPlateSpeedMetersPerSecond,
        .netLithosphereRotationRadiansPerSecond = state.tectonicPlates.netLithosphereRotationRadiansPerSecond,
        .divergentBoundaryLengthMeters = state.tectonicPlates.divergentBoundaryLengthMeters,
        .convergentBoundaryLengthMeters = state.tectonicPlates.convergentBoundaryLengthMeters,
        .transformBoundaryLengthMeters = state.tectonicPlates.transformBoundaryLengthMeters,
        .meanLithosphereStressPascals = state.tectonicPlates.meanLithosphereStressPascals,
        .maximumLithosphereStressPascals = state.tectonicPlates.maximumLithosphereStressPascals,
        .meanLithosphereDamage = state.tectonicPlates.meanLithosphereDamage,
        .rupturedEdgeFraction = state.tectonicPlates.rupturedEdgeFraction,
        .plateTectonicsOnsetAgeYears = state.tectonicPlates.plateTectonicsOnsetAgeYears,
        .continentalAreaFraction = state.crust.continentalAreaFraction,
        .meanCrustThicknessMeters = state.crust.meanCrustThicknessMeters,
        .meanOceanicCrustThicknessMeters = state.crust.meanOceanicCrustThicknessMeters,
        .meanContinentalCrustThicknessMeters = state.crust.meanContinentalCrustThicknessMeters,
        .maximumCrustThicknessMeters = state.crust.maximumCrustThicknessMeters,
        .meanOceanicLithosphereAgeYears = state.crust.meanOceanicCrustAgeYears,
        .maximumOceanicLithosphereAgeYears = state.crust.maximumOceanicCrustAgeYears,
        .meanContinentalLithosphereAgeYears = state.crust.meanContinentalCrustAgeYears,
        .divergentRidgeLengthMeters = state.crust.totalOceanicRidgeLengthMeters,
        .continentalRiftLengthMeters = state.crust.totalContinentalRiftLengthMeters,
        .oceanicSubductionLengthMeters = state.crust.totalSubductionLengthMeters,
        .continentalCollisionLengthMeters = state.crust.totalCollisionLengthMeters,
        .meanSlabPullForcePerMeterNewtons = state.crust.meanSlabPullForcePerMeterNewtons,
        .crustInitialTotalSilicateMassKilograms = state.crust.massLedger.initialTotalSilicateMassKilograms,
        .crustCurrentMantleMassKilograms = state.crust.massLedger.currentMantleMassKilograms,
        .crustTotalOceanicBasaltMassKilograms = state.crust.massLedger.totalOceanicBasaltMassKilograms,
        .crustTotalContinentalFelsicMassKilograms = state.crust.massLedger.totalContinentalFelsicMassKilograms,
        .crustTotalSedimentMassKilograms = state.crust.massLedger.totalSedimentMassKilograms,
        .crustTotalRadiogenicMassKilograms = state.crust.massLedger.totalCrustRadiogenicMassKilograms,
        .crustRelativeRadiogenicBalanceResidual = state.crust.massLedger.relativeRadiogenicBalanceResidual,
        .crustMassBalanceResidualKilograms = state.crust.massLedger.massBalanceResidualKilograms,
        .crustRelativeMassBalanceResidual = state.crust.massLedger.relativeMassBalanceResidual,
        .crustMaximumSubstepRelativeMassResidual = state.crust.massLedger.maximumSubstepRelativeMassResidual,
        .crustAccumulatedAbsoluteRelativeMassResidual = state.crust.massLedger.accumulatedAbsoluteRelativeMassResidual,
        .crustMassBalanceWithinTolerance = state.crust.massLedger.massBalanceWithinTolerance,
        .continentalCrustOnsetAgeYears = state.crust.continentalCrustOnsetAgeYears,
        .minimumElevationMeters = state.isostasy.minimumElevationMeters,
        .maximumElevationMeters = state.isostasy.maximumElevationMeters,
        .meanElevationMeters = state.isostasy.meanElevationMeters,
        .meanOceanicElevationMeters = state.isostasy.meanOceanicElevationMeters,
        .meanContinentalElevationMeters = state.isostasy.meanContinentalElevationMeters,
        .meanMohoDepthMeters = state.isostasy.meanMohoDepthMeters,
        .maximumMohoDepthMeters = state.isostasy.maximumMohoDepthMeters,
        .oceanicModalElevationMeters = state.isostasy.oceanicModalElevationMeters,
        .continentalModalElevationMeters = state.isostasy.continentalModalElevationMeters,
        .hypsometricBimodalitySeparationMeters = state.isostasy.hypsometricBimodalitySeparationMeters,
        .maximumIsostaticDisequilibriumMeters = state.isostasy.maximumIsostaticDisequilibriumMeters,
        .hypsometricAreaFractions = state.isostasy.hypsometricAreaFractions,
        .probedSecularCellIndex = std::nullopt,
        .secularTotalCellCount = 0U,
    };
    if (state.grid != nullptr && !state.cells.empty() && state.cells.size() == state.grid->totalCellCount) {
        reading.secularTotalCellCount = static_cast<std::uint32_t>(state.cells.size());
        std::optional<std::uint32_t> resolvedCellIndex;
        if (prelocatedSecularCellIndex && *prelocatedSecularCellIndex < state.cells.size()) {
            resolvedCellIndex = static_cast<std::uint32_t>(*prelocatedSecularCellIndex);
        } else {
            const double lengthSquared = glm::dot(probeUnitDirection, probeUnitDirection);
            if (std::isfinite(probeUnitDirection.x) && std::isfinite(probeUnitDirection.y) &&
                std::isfinite(probeUnitDirection.z) && std::isfinite(lengthSquared) && lengthSquared > 0.0) {
                const glm::dvec3 normalized = glm::normalize(probeUnitDirection);
                const std::uint32_t located =
                    simulation::sphere::locateVoronoiCell(*state.grid, {normalized.x, normalized.y, normalized.z});
                if (located < state.cells.size()) {
                    resolvedCellIndex = located;
                }
            }
        }
        if (resolvedCellIndex) {
            const std::uint32_t cellIndex = *resolvedCellIndex;
            const auto& cell = state.cells[cellIndex];
            reading.probedSecularCellIndex = cellIndex;
            reading.probedMantlePotentialTemperatureKelvin = cell.mantlePotentialTemperatureKelvin;
            reading.probedLowerMantlePotentialTemperatureKelvin = cell.lowerMantlePotentialTemperatureKelvin;
            reading.probedGeothermalHeatFluxWattsPerSquareMeter = cell.geothermalHeatFluxWattsPerSquareMeter;
            reading.probedMantleToCrustHeatFluxWattsPerSquareMeter = cell.mantleToCrustHeatFluxWattsPerSquareMeter;
            reading.probedMantleMeltFraction = cell.mantleMeltFraction;
            reading.probedThermalLithosphereThicknessMeters = cell.thermalLithosphereThicknessMeters;
            reading.probedMantleDynamicViscosityPascalSeconds = cell.mantleDynamicViscosityPascalSeconds;
            reading.probedMantleHorizontalSpeedMetersPerSecond = cell.mantleHorizontalSpeedMetersPerSecond;
            reading.probedMantleUpwellingVelocityMetersPerSecond = cell.mantleUpwellingVelocityMetersPerSecond;
            if (cellIndex < state.tectonicPlates.cells.size()) {
                const auto& cellPlate = state.tectonicPlates.cells[cellIndex];
                reading.probedPlateIdentifier = cellPlate.plateIdentifier;
                reading.probedPlateSpeedMetersPerSecond = cellPlate.plateSpeedMetersPerSecond;
                reading.probedLithosphereStressPascals = cellPlate.lithosphereStressPascals;
                reading.probedLithosphereYieldStrengthPascals = cellPlate.lithosphereYieldStrengthPascals;
                reading.probedLithosphereDamage = cellPlate.lithosphereDamage;
            }
            if (cellIndex < state.crust.cells.size()) {
                const auto& cellCrust = state.crust.cells[cellIndex];
                reading.probedCrustThicknessMeters = cellCrust.crustThicknessMeters;
                reading.probedContinentalCrustFraction = cellCrust.continentalCrustFraction;
                reading.probedIsContinentalCrust = simulation::crustEvolution::isContinentalCrustCell(cellCrust);
                reading.probedMeanCrustDensityKilogramsPerCubicMeter = cellCrust.meanCrustDensityKilogramsPerCubicMeter;
                reading.probedLithosphereAgeYears =
                    cellCrust.lithosphereAgeSeconds / simulation::chronology::secondsPerJulianYear;
                reading.probedHotspotVolcanicFluxKilogramsPerSquareMeterSecond =
                    cellCrust.hotspotVolcanicFluxKilogramsPerSquareMeterSecond;
                reading.probedArcMagmatismFluxKilogramsPerSquareMeterSecond =
                    cellCrust.arcMagmatismFluxKilogramsPerSquareMeterSecond;
                reading.probedCrustMeanTemperatureKelvin = cellCrust.crustMeanTemperatureKelvin;
                reading.probedCrustRadiogenicHeatFluxWattsPerSquareMeter =
                    cellCrust.crustRadiogenicHeatFluxWattsPerSquareMeter;
                reading.probedSlabCoolingHeatFluxWattsPerSquareMeter = cellCrust.slabCoolingHeatFluxWattsPerSquareMeter;
            }
            if (cellIndex < state.isostasy.cells.size()) {
                const auto& cellIsostasy = state.isostasy.cells[cellIndex];
                reading.probedSurfaceElevationMeters = cellIsostasy.surfaceElevationMeters;
                reading.probedEquilibriumElevationMeters = cellIsostasy.equilibriumElevationMeters;
                reading.probedAiryCrustalBuoyancyMeters = cellIsostasy.airyCrustalBuoyancyMeters;
                reading.probedThermalPrattSubsidenceMeters = cellIsostasy.thermalPrattSubsidenceMeters;
                reading.probedDynamicTopographyMeters = cellIsostasy.dynamicTopographyMeters;
                reading.probedTrenchFlexureMeters = cellIsostasy.trenchFlexureMeters;
                reading.probedMohoDepthMeters = cellIsostasy.mohoDepthMeters;
                reading.probedIsostaticAdjustmentRateMetersPerSecond =
                    cellIsostasy.isostaticAdjustmentRateMetersPerSecond;
            }
        }
    }
    return reading;
}

} // namespace derivean::application
