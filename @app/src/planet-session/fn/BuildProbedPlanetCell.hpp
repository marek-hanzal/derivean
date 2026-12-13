#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet/schema/PlanetState.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application {

[[nodiscard]] inline std::optional<ProbedPlanetCell> buildProbedPlanetCell(
    const glm::dvec3& unitDirection, const simulation::planet::PlanetState& planet) noexcept {
    const double squaredLength = glm::dot(unitDirection, unitDirection);
    if (!planet.grid || !std::isfinite(squaredLength) || squaredLength <= 0.) {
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
    if (gridCellIndex >= grid.totalCellCount || gridCellIndex >= grid.cellAreasSquareMeters.size() ||
        gridCellIndex >= planet.incidentSolarIrradianceWattsPerSquareMeter.size()) {
        return {};
    }
    if (!planet.materials || !planet.materials->inventory || planet.materials->inventory->grid != planet.grid) {
        return {};
    }
    const auto& inventory = *planet.materials->inventory;
    if (!inventory.surfaceDisplacementsMeters.empty() &&
        inventory.surfaceDisplacementsMeters.size() != grid.totalCellCount) {
        return {};
    }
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
        .surfaceHeightMeters = world::surfaceDisplacementMeters(inventory, gridCellIndex),
        .gridCellAreaSquareKilometers = area * 1.0e-6,
        .incidentSolarIrradianceWattsPerSquareMeter = planet.incidentSolarIrradianceWattsPerSquareMeter[gridCellIndex],
        .incidentSolarEnergyJoulesPerSquareMeter = readIncidentSolarEnergyJoulesPerSquareMeter(planet, gridCellIndex),
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
