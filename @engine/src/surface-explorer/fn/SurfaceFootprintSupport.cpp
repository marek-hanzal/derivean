#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace detail {

glm::ivec2 computeSurfaceFootCell(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto cells = explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter);
    if (!explorer.terrainChartYawOffsetRadians) {
        return glm::ivec2(glm::floor(cells));
    }
    const auto index = [&](double coordinate) {
        const double cut = std::round(coordinate);
        const double uncertainty = chartProjectionRoundoff * radiusMeters * surfaceCellsPerMeter;
        return static_cast<int>(std::abs(coordinate - cut) <= uncertainty ? cut : std::floor(coordinate));
    };
    return {index(cells.x), index(cells.y)};
}

glm::dvec3 computeSurfaceColumnDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                         glm::ivec2 cell) noexcept {
    const auto center = readSurfaceVoxelCellCenterMeters(cell) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
}

double fitSurfaceFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                                     double requestedMeters, const SurfaceRelief* previous) noexcept {
    std::array<std::pair<double, double>, surfaceFootprintWidthCells * surfaceFootprintWidthCells> excluded;
    auto end = excluded.begin();
    double floor = -std::numeric_limits<double>::infinity();
    bool blocked = false;
    visitSurfaceFootprint(explorer, radiusMeters, relief, [&](glm::dvec3 direction, const SurfaceVoxelColumn& column) {
        const double lower = readSurfaceSupportElevationMeters(column, true);
        floor = std::max(floor, lower);
        bool intersects = requestedMeters < lower;
        if (hasSurfaceGap(column)) {
            const double ceiling = computeHighestFeetInSurfaceGapMeters(column);
            const double top = surfaceVoxelColumnElevationMeters(column);
            *end++ = {ceiling, top};
            intersects = intersects || (requestedMeters > ceiling && requestedMeters < top);
        }
        if (intersects && (!previous || column != sampleSurfaceVoxelColumn(*previous, direction))) {
            blocked = true;
        }
    });
    if (!blocked) {
        return requestedMeters;
    }

    std::sort(excluded.begin(), end);
    double best = std::numeric_limits<double>::infinity();
    for (auto interval = excluded.begin(); interval != end; ++interval) {
        const auto [ceiling, top] = *interval;
        if (floor <= ceiling) {
            const double candidate = std::clamp(requestedMeters, floor, ceiling);
            if (std::abs(candidate - requestedMeters) < std::abs(best - requestedMeters)) {
                best = candidate;
            }
        }
        floor = std::max(floor, top);
    }
    const double outside = std::max(floor, requestedMeters);
    return std::abs(best - requestedMeters) <= std::abs(outside - requestedMeters) ? best : outside;
}

} // namespace detail

glm::dvec3 surfaceGroundDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto cell = detail::computeSurfaceFootCell(explorer, radiusMeters);
    return detail::computeSurfaceColumnDirection(explorer, radiusMeters, cell);
}

double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    const auto column = sampleSurfaceVoxelColumn(*relief, surfaceGroundDirection(explorer, radiusMeters));
    return detail::readSurfaceSupportElevationMeters(column, explorer.insideSurfaceGap);
}

SurfaceEyeVerticalBounds computeSurfaceEyeVerticalBounds(const SurfaceExplorer& explorer, double radiusMeters,
                                                         const SurfaceRelief* relief) noexcept {
    const double feetElevationMeters =
        hasActiveAbsoluteFlightElevation(explorer)
            ? explorer.absoluteFlightElevationMeters
            : (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters);
    const double normalEyeElevationMeters = feetElevationMeters + eyeHeightMeters;
    double minimumEyeElevationMeters = feetElevationMeters + minimumEyeClearanceAboveFloorMeters;
    double maximumEyeElevationMeters = std::numeric_limits<double>::infinity();
    if (relief != nullptr) {
        detail::visitSurfaceFootprint(
            explorer, radiusMeters, *relief, [&](glm::dvec3, const SurfaceVoxelColumn& column) {
                double floorMeters = surfaceVoxelColumnElevationMeters(column);
                if (hasSurfaceGap(column)) {
                    const double ceilingMeters = column.ceilingLayer * surfaceVoxelHeightMeters;
                    if (feetElevationMeters < ceilingMeters) {
                        maximumEyeElevationMeters =
                            std::min(maximumEyeElevationMeters, ceilingMeters - eyeCeilingClearanceMeters);
                        floorMeters = column.floorLayer * surfaceVoxelHeightMeters;
                    }
                }
                if (floorMeters <= feetElevationMeters + surfacePlayerSkinMeters) {
                    minimumEyeElevationMeters =
                        std::max(minimumEyeElevationMeters, floorMeters + minimumEyeClearanceAboveFloorMeters);
                }
            });
    }
    const double maximumOffsetMeters =
        std::min(maximumStepSmoothingOffsetMeters, maximumEyeElevationMeters - normalEyeElevationMeters);
    const double minimumOffsetMeters =
        std::min(maximumOffsetMeters,
                 std::max(-maximumTotalVisualEyeDropMeters, minimumEyeElevationMeters - normalEyeElevationMeters));
    return {minimumOffsetMeters, maximumOffsetMeters};
}

double fitSurfaceFootprintMeters(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                                 double feetElevationMeters) noexcept {
    return detail::fitSurfaceFeetElevationMeters(explorer, radiusMeters, relief, feetElevationMeters);
}

bool fitsSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                          double feetElevationMeters) noexcept {
    const double fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, relief, feetElevationMeters);
    return std::abs(fitted - feetElevationMeters) <= surfacePlayerContactToleranceMeters;
}

} // namespace derivean::engine::surfaceExplorer
