#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::seismicMechanics {

ActiveFaultForecast findNearestActiveFaultAndNaturalQuakeForecast(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief, std::uint64_t planetSeed,
    double planetRadiusMeters, const glm::dvec3& referenceDirectionUnit,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp, double maximumLookaheadSeconds) noexcept {
    ActiveFaultForecast forecast{};
    if (relief == nullptr || relief->planetaryCells == nullptr || relief->planetaryCells->grid == nullptr ||
        snapshot == nullptr || snapshot->columns() == nullptr) {
        return forecast;
    }
    const auto& surfaceGrid = *relief->planetaryCells->grid;
    const auto& columns = *snapshot->columns();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || columns.strainRatePerSecond.size() != cellCount) {
        return forecast;
    }
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double directionLength = glm::length(referenceDirectionUnit);
    const glm::dvec3 normalizedReference = (std::isfinite(directionLength) && directionLength > 1.0e-9)
                                               ? (referenceDirectionUnit / directionLength)
                                               : glm::dvec3{0.0, 1.0, 0.0};

    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    std::uint32_t bestCellIndex = 0U;
    double bestStrainRate = 0.0;
    double bestDamage = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double strainRate = std::isfinite(columns.strainRatePerSecond[cellIndex])
                                      ? std::max(0.0, columns.strainRatePerSecond[cellIndex])
                                      : 0.0;
        const double damage =
            (cellIndex < columns.brittleDamage.size() && std::isfinite(columns.brittleDamage[cellIndex]))
                ? std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0)
                : 0.0;
        if (!(strainRate > minimumSeismicStrainRatePerSecond) || damage < 0.05) {
            continue;
        }
        const auto& rawDirection = surfaceGrid.cellDirections[cellIndex];
        const double dot = std::clamp(rawDirection.coordinateX * normalizedReference.x +
                                          rawDirection.coordinateY * normalizedReference.y +
                                          rawDirection.coordinateZ * normalizedReference.z,
                                      -1.0, 1.0);
        const double distanceMeters = safeRadius * std::acos(dot);
        if (distanceMeters < bestDistanceMeters) {
            bestDistanceMeters = distanceMeters;
            bestCellIndex = cellIndex;
            bestStrainRate = strainRate;
            bestDamage = damage;
        }
    }
    if (!std::isfinite(bestDistanceMeters)) {
        return forecast;
    }
    const auto& faultRawDirection = surfaceGrid.cellDirections[bestCellIndex];
    const glm::dvec3 faultUnit = glm::normalize(
        glm::dvec3{faultRawDirection.coordinateX, faultRawDirection.coordinateY, faultRawDirection.coordinateZ});
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({faultUnit.x, faultUnit.y, faultUnit.z});
    forecast.foundActiveFault = true;
    forecast.surfaceCellIndex = bestCellIndex;
    forecast.unitDirection = faultUnit;
    forecast.latitudeDegrees = geographic.latitudeDegrees;
    forecast.longitudeDegrees = geographic.longitudeDegrees;
    forecast.greatCircleDistanceMeters = bestDistanceMeters;
    forecast.strainRatePerSecond = bestStrainRate;
    forecast.plasticDamage = bestDamage;

    const double clampedLookahead = std::clamp(maximumLookaheadSeconds, 60.0, 86'400.0);
    const liveSurfaceTime::ExactLiveSurfaceTimestamp searchEnd =
        liveSurfaceTime::advanceLiveSurfaceTimestamp(currentTimestamp, clampedLookahead);
    const auto upcomingEvents = generateTectonicSeismicEventsInInterval(planetSeed, currentTimestamp, searchEnd,
                                                                        snapshot, relief, faultUnit, safeRadius);
    if (!upcomingEvents.empty()) {
        const auto& nextEvent = upcomingEvents.front();
        forecast.hasUpcomingNaturalQuake = true;
        forecast.nextNaturalQuakeTimestamp = nextEvent.originTimestamp;
        forecast.nextNaturalQuakeEtaSeconds = std::max(
            0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(nextEvent.originTimestamp, currentTimestamp));
        forecast.nextNaturalQuakeMomentMagnitude = nextEvent.momentMagnitude;
    }
    return forecast;
}

} // namespace derivean::engine::seismicMechanics
