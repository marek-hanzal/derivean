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
#include "time/type/SimulationClock.hpp"

#include <glm/geometric.hpp>

namespace derivean::application {

[[nodiscard]] inline ProbedPlanetCell buildProbedPlanetCell(
    const glm::dvec3& unitDirection,
    const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& regionalRelief,
    const simulation::time::SimulationClock& confirmedClock,
    const simulation::astronomy::PlanetaryAstronomyState& planetAstronomy,
    double radiusMeters
) noexcept {
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const std::size_t regionIndex = simulation::postImpact::locatePostImpactPlanetRegion(
        {normalizedDirection.x, normalizedDirection.y, normalizedDirection.z});
    const auto geographicCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
        {normalizedDirection.x, normalizedDirection.y, normalizedDirection.z});
    const bool hasCalendar = simulation::chronology::isPlanetGenerationComplete(confirmedClock);
    const double localSolarSecondOfDay = hasCalendar
        ? static_cast<double>(simulation::astronomy::computeMeanSolarCalendar(
              planetAstronomy.elapsedMeanSolarDays, geographicCoordinates.longitudeDegrees).secondOfDay)
        : 0.0;
    return ProbedPlanetCell{
        .unitDirection = normalizedDirection,
        .regionIndex = regionIndex,
        .latitudeDegrees = geographicCoordinates.latitudeDegrees,
        .longitudeDegrees = geographicCoordinates.longitudeDegrees,
        .surfaceTemperatureKelvin = cooling.surfaceTemperaturesKelvin[regionIndex],
        .solidDepthMeters = cooling.surfaceContraction[regionIndex].solidDepthMeters,
        .elevationMeters = engine::surfaceExplorer::readRegionalSurfaceElevationMeters(
            regionalRelief, normalizedDirection, radiusMeters),
        .localSolarSecondOfDay = localSolarSecondOfDay,
        .hasLocalSolarTime = hasCalendar,
    };
}

} // namespace derivean::application
