#pragma once

#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::application {

[[nodiscard]] inline SecularThermalDiagnosticsReading buildSecularThermalDiagnosticsReading(
    const simulation::secularThermal::SecularThermalPlanetState& state, const glm::dvec3& probeUnitDirection) noexcept {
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
        .radiogenicPowerWatts = state.radiogenicPowerWatts,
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
        .probedSecularCellIndex = std::nullopt,
        .secularTotalCellCount = 0U,
    };
    if (state.grid != nullptr && !state.cells.empty() && state.cells.size() == state.grid->totalCellCount) {
        reading.secularTotalCellCount = static_cast<std::uint32_t>(state.cells.size());
        const double lengthSquared = glm::dot(probeUnitDirection, probeUnitDirection);
        if (std::isfinite(probeUnitDirection.x) && std::isfinite(probeUnitDirection.y) &&
            std::isfinite(probeUnitDirection.z) && std::isfinite(lengthSquared) && lengthSquared > 0.0) {
            const glm::dvec3 normalized = glm::normalize(probeUnitDirection);
            const std::uint32_t cellIndex =
                simulation::sphere::locateVoronoiCell(*state.grid, {normalized.x, normalized.y, normalized.z});
            if (cellIndex < state.cells.size()) {
                const auto& cell = state.cells[cellIndex];
                reading.probedSecularCellIndex = cellIndex;
                reading.probedMantlePotentialTemperatureKelvin = cell.mantlePotentialTemperatureKelvin;
                reading.probedLowerMantlePotentialTemperatureKelvin = cell.lowerMantlePotentialTemperatureKelvin;
                reading.probedGeothermalHeatFluxWattsPerSquareMeter = cell.geothermalHeatFluxWattsPerSquareMeter;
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
            }
        }
    }
    return reading;
}

} // namespace derivean::application
