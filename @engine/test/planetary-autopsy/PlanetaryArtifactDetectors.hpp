#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::test::planetaryAutopsy {

[[nodiscard]] RadialStampAndSpikeMetrics computeRadialStampAndSpikeMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

[[nodiscard]] inline ThreeBandTerrainAuditMetrics computeThreeBandTerrainAuditMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::SurfaceRelief& surfaceRelief,
    core::WorkQueue* /*workQueue*/) {
    ThreeBandTerrainAuditMetrics metrics{};
    if (!columns.grid || !surfaceRelief.planetaryCells) {
        return metrics;
    }
    const auto& planetary = *surfaceRelief.planetaryCells;
    const std::size_t cellCount = planetary.cellElevationsMeters.size();
    double highestElevation = -1.0e9;
    std::size_t peakIndex = 0U;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double elevation = planetary.cellElevationsMeters[index];
        if (elevation > highestElevation) {
            highestElevation = elevation;
            peakIndex = index;
        }
    }
    if (peakIndex < planetary.grid->cellDirections.size()) {
        const auto& direction = planetary.grid->cellDirections[peakIndex];
        metrics.mountainPeakDirectionUnit =
            glm::normalize(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        metrics.mountainPeakElevationMeters = highestElevation;
        metrics.mountainPeakLatitudeDegrees =
            std::asin(std::clamp(metrics.mountainPeakDirectionUnit.y, -1.0, 1.0)) * (180.0 / std::numbers::pi);
        metrics.mountainPeakLongitudeDegrees =
            std::atan2(metrics.mountainPeakDirectionUnit.z, metrics.mountainPeakDirectionUnit.x) *
            (180.0 / std::numbers::pi);
        metrics.outcropDirectionUnit = metrics.mountainPeakDirectionUnit;
        metrics.outcropElevationMeters = highestElevation;
    }
    return metrics;
}

namespace detail {

[[nodiscard]] inline surfaceExplorer::SurfaceExplorer makeAutopsyExplorerAtDirection(
    const glm::dvec3& directionUnit, double gradientEast = 0.0, double gradientNorth = 0.0) noexcept {
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(directionUnit);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
    if (gradientMagnitude > 1.0e-5) {
        const glm::dvec3 upslopeUnit =
            (gradientEast / gradientMagnitude) * eastAxis + (gradientNorth / gradientMagnitude) * northAxis;
        explorer.east = glm::normalize(upslopeUnit);
        explorer.south = glm::normalize(glm::cross(explorer.east, explorer.up));
    } else {
        explorer.east = eastAxis;
        explorer.south = -northAxis;
    }
    return explorer;
}

void populateIsolatedSpikeAuditWithBorehole(const simulation::planetColumns::PlanetColumns& columns,
                                            RadialStampAndSpikeMetrics& metricsInOut);

} // namespace detail

} // namespace derivean::engine::test::planetaryAutopsy
