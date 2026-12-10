#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-surface-relief/fn/ReadRegionalSurfaceElevation.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "time/type/SimulationClock.hpp"

#include <glm/geometric.hpp>
#include <span>

namespace derivean::application {

[[nodiscard]] inline ProbedPlanetCell buildProbedPlanetCell(
    const glm::dvec3& unitDirection, const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& regionalRelief,
    const simulation::time::SimulationClock& confirmedClock,
    const simulation::astronomy::PlanetaryAstronomyState& planetAstronomy, double radiusMeters,
    const simulation::sphere::VoronoiSphereGrid* activeDisplayGrid = nullptr,
    std::span<const double> displayCellTemperatures = {}) noexcept {
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const simulation::math::Vector3Double sphereDirection{
        normalizedDirection.x,
        normalizedDirection.y,
        normalizedDirection.z,
    };
    const std::size_t regionIndex = simulation::postImpact::locatePostImpactPlanetRegion(sphereDirection);
    const auto& displayGrid = (activeDisplayGrid != nullptr && activeDisplayGrid->totalCellCount > 0U)
                                  ? *activeDisplayGrid
                                  : simulation::postImpact::postImpactPlanetGrid();
    const std::size_t gridCellIndex = simulation::sphere::locateVoronoiCell(displayGrid, sphereDirection);
    const std::uint8_t polygonSideCount = gridCellIndex < displayGrid.cellPolygonVertexCounts.size()
                                              ? displayGrid.cellPolygonVertexCounts[gridCellIndex]
                                              : 0U;
    const double cellAreaSquareKilometers = gridCellIndex < displayGrid.cellAreasSquareMeters.size()
                                                ? displayGrid.cellAreasSquareMeters[gridCellIndex] * 1.0e-6
                                                : 0.0;

    const auto geographicCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(sphereDirection);
    const bool hasCalendar = simulation::chronology::isPlanetGenerationComplete(confirmedClock);
    const double localSolarSecondOfDay =
        hasCalendar
            ? static_cast<double>(simulation::astronomy::computeMeanSolarCalendar(
                                      planetAstronomy.elapsedMeanSolarDays, geographicCoordinates.longitudeDegrees)
                                      .secondOfDay)
            : 0.0;
    const double authoritativeTemperatureKelvin = cooling.surfaceTemperaturesKelvin[regionIndex];
    const double projectedTemperatureKelvin = gridCellIndex < displayCellTemperatures.size()
                                                  ? displayCellTemperatures[gridCellIndex]
                                                  : authoritativeTemperatureKelvin;
    return ProbedPlanetCell{
        .unitDirection = normalizedDirection,
        .regionIndex = regionIndex,
        .gridCellIndex = gridCellIndex,
        .gridTotalCellCount = displayGrid.totalCellCount,
        .gridPolygonSideCount = polygonSideCount,
        .gridCellAreaSquareKilometers = cellAreaSquareKilometers,
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .surfaceTemperatureKelvin = authoritativeTemperatureKelvin,
        .projectedSurfaceTemperatureKelvin = projectedTemperatureKelvin,
        .solidDepthMeters = cooling.surfaceContraction[regionIndex].solidDepthMeters,
        .elevationMeters = engine::surfaceExplorer::readRegionalSurfaceElevationMeters(
            regionalRelief, normalizedDirection, radiusMeters),
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
