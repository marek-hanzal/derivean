#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet/schema/PlanetState.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "time/schema/SimulationClock.hpp"

#include <glm/geometric.hpp>

namespace derivean::application {

[[nodiscard]] inline ProbedPlanetCell buildProbedPlanetCell(const glm::dvec3& unitDirection,
                                                            const simulation::planet::PlanetState& planet) noexcept {
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const simulation::math::Vector3Double sphereDirection{
        normalizedDirection.x,
        normalizedDirection.y,
        normalizedDirection.z,
    };

    const auto& grid = *planet.grid;
    const auto gridCellIndex = simulation::sphere::locateVoronoiCell(grid, sphereDirection);
    const auto& magma = planet.materials->magmaOcean.cells[gridCellIndex];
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
        .gridPolygonSideCount = grid.cellPolygonVertexCounts[gridCellIndex],
        .gridCellAreaSquareKilometers = grid.cellAreasSquareMeters[gridCellIndex] * 1.0e-6,
        .incidentSolarIrradianceWattsPerSquareMeter = planet.incidentSolarIrradianceWattsPerSquareMeter[gridCellIndex],
        .incidentSolarEnergyJoulesPerSquareMeter = readIncidentSolarEnergyJoulesPerSquareMeter(planet, gridCellIndex),
        .silicateMassKilograms = magma.silicateMassKilograms,
        .enthalpyJoules = magma.enthalpyJoules,
        .potentialTemperatureKelvin = magma.potentialTemperatureKelvin,
        .meltFraction = magma.meltFraction,
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
