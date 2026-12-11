#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/schema/SimulationClock.hpp"

#include <glm/geometric.hpp>
#include <span>

namespace derivean::application {

[[nodiscard]] inline ProbedPlanetCell buildProbedPlanetCell(
    const glm::dvec3& unitDirection, const simulation::secularThermal::SecularThermalPlanetState& secularState,
    const engine::surfaceExplorer::SurfaceRelief* surfaceRelief,
    const simulation::time::SimulationClock& confirmedClock,
    const simulation::astronomy::PlanetaryAstronomyState& planetAstronomy,
    const simulation::sphere::VoronoiSphereGrid* activeDisplayGrid = nullptr,
    std::span<const double> displayCellTemperatures = {}) noexcept {
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const simulation::math::Vector3Double sphereDirection{
        normalizedDirection.x,
        normalizedDirection.y,
        normalizedDirection.z,
    };

    const bool hasSecularGrid = secularState.grid != nullptr &&
                                secularState.cells.size() == secularState.grid->totalCellCount &&
                                secularState.grid->totalCellCount > 0U;
    const std::size_t secularCellIndex =
        hasSecularGrid ? simulation::sphere::locateVoronoiCell(*secularState.grid, sphereDirection) : 0U;

    const simulation::sphere::VoronoiSphereGrid* displayGrid =
        (activeDisplayGrid != nullptr && activeDisplayGrid->totalCellCount > 0U)
            ? activeDisplayGrid
            : (hasSecularGrid ? secularState.grid.get() : nullptr);
    const std::size_t gridCellIndex =
        displayGrid != nullptr ? simulation::sphere::locateVoronoiCell(*displayGrid, sphereDirection) : 0U;
    const std::size_t gridTotalCellCount = displayGrid != nullptr ? displayGrid->totalCellCount : 0U;
    const std::uint8_t polygonSideCount =
        (displayGrid != nullptr && gridCellIndex < displayGrid->cellPolygonVertexCounts.size())
            ? displayGrid->cellPolygonVertexCounts[gridCellIndex]
            : 0U;
    const double cellAreaSquareKilometers =
        (displayGrid != nullptr && gridCellIndex < displayGrid->cellAreasSquareMeters.size())
            ? displayGrid->cellAreasSquareMeters[gridCellIndex] * 1.0e-6
            : 0.0;

    const auto geographicCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(sphereDirection);
    const bool hasCalendar = simulation::chronology::isPlanetGenerationComplete(confirmedClock);
    const double localSolarSecondOfDay =
        hasCalendar
            ? static_cast<double>(simulation::astronomy::computeMeanSolarCalendar(
                                      planetAstronomy.elapsedMeanSolarDays, geographicCoordinates.longitudeDegrees)
                                      .secondOfDay)
            : 0.0;

    const double authoritativeTemperatureKelvin =
        hasSecularGrid ? secularState.cells[secularCellIndex].surfaceTemperatureKelvin : 0.0;
    const double projectedTemperatureKelvin = gridCellIndex < displayCellTemperatures.size()
                                                  ? displayCellTemperatures[gridCellIndex]
                                                  : authoritativeTemperatureKelvin;
    const double lithosphereThicknessMeters =
        hasSecularGrid ? secularState.cells[secularCellIndex].thermalLithosphereThicknessMeters : 0.0;
    const double elevationMeters =
        surfaceRelief != nullptr
            ? engine::surfaceExplorer::sampleSurfaceReliefElevationMeters(*surfaceRelief, normalizedDirection)
            : 0.0;

    return ProbedPlanetCell{
        .unitDirection = normalizedDirection,
        .secularCellIndex = secularCellIndex,
        .gridCellIndex = gridCellIndex,
        .gridTotalCellCount = gridTotalCellCount,
        .gridPolygonSideCount = polygonSideCount,
        .gridCellAreaSquareKilometers = cellAreaSquareKilometers,
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .surfaceTemperatureKelvin = authoritativeTemperatureKelvin,
        .projectedSurfaceTemperatureKelvin = projectedTemperatureKelvin,
        .lithosphereThicknessMeters = lithosphereThicknessMeters,
        .elevationMeters = elevationMeters,
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
