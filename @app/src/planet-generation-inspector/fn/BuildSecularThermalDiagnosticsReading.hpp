#pragma once

#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::application {

[[nodiscard]] inline SecularThermalDiagnosticsReading buildSecularThermalDiagnosticsReading(
    const simulation::secularThermal::SecularThermalPlanetState& state,
    const glm::dvec3& probeUnitDirection
) noexcept {
    SecularThermalDiagnosticsReading reading{
        .meanMantlePotentialTemperatureKelvin = state.meanMantlePotentialTemperatureKelvin,
        .meanSurfaceTemperatureKelvin = state.meanSurfaceTemperatureKelvin,
        .meanGeothermalHeatFluxWattsPerSquareMeter = state.meanGeothermalHeatFluxWattsPerSquareMeter,
        .totalGeothermalPowerWatts = state.totalGeothermalPowerWatts,
        .meanMantleMeltFraction = state.meanMantleMeltFraction,
        .radiogenicPowerWatts = state.radiogenicPowerWatts,
        .coreMantleBoundaryTemperatureKelvin = state.core.coreMantleBoundaryTemperatureKelvin,
        .coreMantleBoundaryTotalPowerWatts = state.core.coreMantleBoundaryTotalPowerWatts,
        .innerCoreRadiusMeters = state.core.innerCoreRadiusMeters,
        .solarConstantWattsPerSquareMeter = state.solarConstantWattsPerSquareMeter,
        .relativeEnergyBalanceResidual = state.ledger.relativeEnergyBalanceResidual,
        .energyBalanceWithinTolerance = state.ledger.energyBalanceWithinTolerance,
        .isMagmaOceanLockedUp = state.isMagmaOceanLockedUp,
        .magmaOceanLockupAgeYears = state.magmaOceanLockupAgeYears,
        .innerCoreNucleationAgeYears = state.innerCoreNucleationAgeYears,
        .completedSubstepCount = state.completedSubstepCount,
    };
    if (state.grid != nullptr && !state.cells.empty() &&
        glm::dot(probeUnitDirection, probeUnitDirection) > 0.0) {
        const glm::dvec3 normalized = glm::normalize(probeUnitDirection);
        const std::uint32_t cellIndex = simulation::sphere::locateVoronoiCell(
            *state.grid, {normalized.x, normalized.y, normalized.z});
        if (cellIndex < state.cells.size()) {
            const auto& cell = state.cells[cellIndex];
            reading.probedMantlePotentialTemperatureKelvin = cell.mantlePotentialTemperatureKelvin;
            reading.probedGeothermalHeatFluxWattsPerSquareMeter = cell.geothermalHeatFluxWattsPerSquareMeter;
            reading.probedMantleMeltFraction = cell.mantleMeltFraction;
            reading.probedThermalLithosphereThicknessMeters = cell.thermalLithosphereThicknessMeters;
        }
    }
    return reading;
}

} // namespace derivean::application
