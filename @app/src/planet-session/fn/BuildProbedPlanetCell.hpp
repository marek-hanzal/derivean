#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-probe/fn/VaporColumn.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet/schema/PlanetState.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application {

[[nodiscard]] inline std::optional<ProbedPlanetCell> buildProbedPlanetCell(
    const glm::dvec3& unitDirection, const simulation::planet::PlanetState& planet) noexcept {
    if (!planet.grid || !planet.materials || !(glm::dot(unitDirection, unitDirection) > 0.)) {
        return {};
    }
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const simulation::math::Vector3Double sphereDirection{
        normalizedDirection.x,
        normalizedDirection.y,
        normalizedDirection.z,
    };

    const auto& grid = *planet.grid;
    const auto gridCellIndex = world::locateSurfaceCell(grid, sphereDirection);
    if (gridCellIndex >= grid.totalCellCount || gridCellIndex >= planet.materials->magmaOcean.cells.size() ||
        gridCellIndex >= planet.materials->atmosphere.columns.size() ||
        gridCellIndex >= planet.incidentSolarIrradianceWattsPerSquareMeter.size()) {
        return {};
    }
    const auto& inventory = planet.materials->inventory;
    if (!inventory || inventory->grid != planet.grid ||
        (!inventory->surfaceDisplacementsMeters.empty() &&
         inventory->surfaceDisplacementsMeters.size() != grid.totalCellCount)) {
        return {};
    }
    const auto& magma = planet.materials->magmaOcean.cells[gridCellIndex];
    const auto& column = planet.materials->atmosphere.columns[gridCellIndex];
    const double area = grid.cellAreasSquareMeters[gridCellIndex];
    const auto geographicCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(sphereDirection);
    const bool hasCalendar = simulation::chronology::isPlanetGenerationComplete(planet.clock);
    const double localSolarSecondOfDay =
        hasCalendar ? static_cast<double>(
                          simulation::astronomy::computeMeanSolarCalendar(planet.astronomy.planet.elapsedMeanSolarDays,
                                                                          geographicCoordinates.longitudeDegrees)
                              .secondOfDay)
                    : 0.0;

    return ProbedPlanetCell{
        .unitDirection = normalizedDirection,
        .gridCellIndex = gridCellIndex,
        .gridTotalCellCount = grid.totalCellCount,
        .surfaceDisplacementMeters = world::surfaceDisplacementMeters(*inventory, gridCellIndex),
        .gridCellAreaSquareKilometers = area * 1.0e-6,
        .incidentSolarIrradianceWattsPerSquareMeter = planet.incidentSolarIrradianceWattsPerSquareMeter[gridCellIndex],
        .incidentSolarEnergyJoulesPerSquareMeter = readIncidentSolarEnergyJoulesPerSquareMeter(planet, gridCellIndex),
        .contactTemperatureKelvin = column.contactTemperatureKelvin,
        .surfacePressurePascals = column.surfacePressurePascals,
        .silicateVaporKilogramsPerSquareMeter = simulation::planet::silicateVaporKilogramsPerSquareMeter(column, area),
        .massFromRockKilogramsPerSquareMeter = column.massFromRockKilograms / area,
        .energyFromRockJoulesPerSquareMeter = column.energyFromRockJoules / area,
        .silicateMassKilograms = magma.silicateMassKilograms,
        .internalEnergyJoules = magma.internalEnergyJoules,
        .potentialTemperatureKelvin = magma.potentialTemperatureKelvin,
        .meltFraction = magma.meltFraction,
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
