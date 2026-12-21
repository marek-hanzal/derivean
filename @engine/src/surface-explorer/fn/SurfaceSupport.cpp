// Cohesive surface explorer support & footprint fitting module (~281 lines): owns authoritative column ground
// sampling, overhang gap clearance, landing/contact elevation fitting, and flight elevation synchronization.
#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] glm::ivec2 footCell(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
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

[[nodiscard]] glm::dvec3 columnDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                         glm::ivec2 cell) noexcept {
    const auto center = readSurfaceVoxelCellCenterMeters(cell) / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
}

[[nodiscard]] double supportMeters(const SurfaceVoxelColumn& column, bool insideGap) noexcept {
    return insideGap && hasSurfaceGap(column) ? column.floorLayer * surfaceVoxelHeightMeters
                                              : surfaceVoxelColumnElevationMeters(column);
}

[[nodiscard]] double highestFeetInGapMeters(const SurfaceVoxelColumn& column) noexcept {
    return column.ceilingLayer * surfaceVoxelHeightMeters - surfacePlayerClearanceMeters;
}

constexpr double reachMeters =
    surfacePlayerRadiusMeters + surfacePlayerSkinMeters - surfacePlayerContactToleranceMeters;
constexpr int footprintExtent = 1 + static_cast<int>(reachMeters * surfaceCellsPerMeter);
constexpr int footprintWidth = 2 * footprintExtent + 1;

template <typename Visit>
void visitFootprint(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                    Visit visit) noexcept {
    constexpr double spacing = 1.0 / surfaceCellsPerMeter;
    const auto center = footCell(explorer, radiusMeters);
    for (int south = -footprintExtent; south <= footprintExtent; ++south) {
        for (int east = -footprintExtent; east <= footprintExtent; ++east) {
            const auto cell = center + glm::ivec2{east, south};
            const auto corner = glm::dvec2(cell) * spacing;
            const auto offset = explorer.chartMeters - glm::clamp(explorer.chartMeters, corner, corner + spacing);
            if (glm::dot(offset, offset) < reachMeters * reachMeters) {
                const auto direction = columnDirection(explorer, radiusMeters, cell);
                visit(direction, sampleSurfaceVoxelColumn(relief, direction));
            }
        }
    }
}

[[nodiscard]] double fitFeetMeters(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                                   double requestedMeters, const SurfaceRelief* previous = nullptr) noexcept {
    std::array<std::pair<double, double>, footprintWidth * footprintWidth> excluded;
    auto end = excluded.begin();
    double floor = -std::numeric_limits<double>::infinity();
    bool blocked = false;
    visitFootprint(explorer, radiusMeters, relief, [&](glm::dvec3 direction, const SurfaceVoxelColumn& column) {
        const double lower = supportMeters(column, true);
        floor = std::max(floor, lower);
        bool intersects = requestedMeters < lower;
        if (hasSurfaceGap(column)) {
            const double ceiling = highestFeetInGapMeters(column);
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

void setFeet(SurfaceExplorer& explorer, const SurfaceVoxelColumn& column, double feetMeters) noexcept {
    explorer.insideSurfaceGap = hasSurfaceGap(column) && feetMeters < column.ceilingLayer * surfaceVoxelHeightMeters;
    const double supportElevationMeters = supportMeters(column, explorer.insideSurfaceGap);
    explorer.altitudeMeters = std::max(0.0, feetMeters - supportElevationMeters);
    if (explorer.flying) {
        explorer.absoluteFlightElevationMeters = supportElevationMeters + explorer.altitudeMeters;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.hasAbsoluteFlightElevation = true;
    } else {
        explorer.hasAbsoluteFlightElevation = false;
        explorer.absoluteFlightElevationMeters = 0.0;
        explorer.synchronizedFlightAltitudeMeters = 0.0;
    }
}

void placeFeet(SurfaceExplorer& explorer, const SurfaceVoxelColumn& column, double previousMeters,
               double fittedMeters) noexcept {
    if ((fittedMeters > previousMeters && explorer.radialVelocityMetersPerSecond < 0.0) ||
        (fittedMeters < previousMeters && explorer.radialVelocityMetersPerSecond > 0.0)) {
        explorer.radialVelocityMetersPerSecond = 0.0;
    }
    setFeet(explorer, column, fittedMeters);
}

} // namespace

glm::dvec3 surfaceGroundDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto cell = footCell(explorer, radiusMeters);
    return columnDirection(explorer, radiusMeters, cell);
}

double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                const SurfaceRelief* relief) noexcept {
    if (!relief) {
        return 0.0;
    }
    const auto column = sampleSurfaceVoxelColumn(*relief, surfaceGroundDirection(explorer, radiusMeters));
    return supportMeters(column, explorer.insideSurfaceGap);
}

void settleSurfaceLanding(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept {
    if (hasPlanetarySurfaceRelief(&relief)) {
        alignTerrainChart(explorer, radiusMeters);
    }
    const auto column = sampleSurfaceVoxelColumn(relief, surfaceGroundDirection(explorer, radiusMeters));
    double landing = surfaceVoxelColumnElevationMeters(column);
    visitFootprint(explorer, radiusMeters, relief, [&](glm::dvec3, const SurfaceVoxelColumn& neighbor) {
        landing = std::max(landing, surfaceVoxelColumnElevationMeters(neighbor));
    });
    explorer.radialVelocityMetersPerSecond = 0.0;
    resetSurfaceExplorerMotionState(explorer);
    explorer.grounded = true;
    setFeet(explorer, column, landing);
    explorer.hasAbsoluteFlightElevation = false;
    explorer.absoluteFlightElevationMeters = 0.0;
    explorer.synchronizedFlightAltitudeMeters = 0.0;
}

void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next) noexcept {
    const auto previousExplorer = explorer;
    const auto before = sampleSurfaceVoxelColumn(previous, surfaceGroundDirection(explorer, radiusMeters));
    const bool chartChanged = hasPlanetarySurfaceRelief(&next) && alignTerrainChart(explorer, radiusMeters);
    if (chartChanged) {
        rotateSurfaceExplorerHorizontalVelocity(previousExplorer, explorer);
    }
    const auto after = sampleSurfaceVoxelColumn(next, surfaceGroundDirection(explorer, radiusMeters));
    const double feet = hasActiveAbsoluteFlightElevation(explorer)
                            ? explorer.absoluteFlightElevationMeters
                            : (supportMeters(before, explorer.insideSurfaceGap) + explorer.altitudeMeters);
    const bool grounded =
        !explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    const bool below = hasSurfaceGap(after) &&
                       (hasSurfaceGap(before) ? explorer.insideSurfaceGap : feet <= highestFeetInGapMeters(after));
    const double floor = supportMeters(after, below);
    double requested = grounded ? floor : std::max(floor, feet);
    if (below && floor <= highestFeetInGapMeters(after)) {
        requested = std::min(requested, highestFeetInGapMeters(after));
    }
    const double fitted = fitFeetMeters(explorer, radiusMeters, next, requested,
                                        requested == feet && !chartChanged ? &previous : nullptr);
    if (fitted != feet || before != after || (explorer.insideSurfaceGap && !hasSurfaceGap(after))) {
        placeFeet(explorer, after, feet, fitted);
        if (!grounded || std::abs(fitted - feet) > maximumStepSmoothingTriggerMeters) {
            explorer.stepSmoothingOffsetMeters = 0.0;
        }
    } else if (explorer.flying) {
        explorer.absoluteFlightElevationMeters = fitted;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.hasAbsoluteFlightElevation = true;
    }
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &next);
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
        visitFootprint(explorer, radiusMeters, *relief, [&](glm::dvec3, const SurfaceVoxelColumn& column) {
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
    return fitFeetMeters(explorer, radiusMeters, relief, feetElevationMeters);
}

bool fitsSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                          double feetElevationMeters) noexcept {
    const double fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, relief, feetElevationMeters);
    return std::abs(fitted - feetElevationMeters) <= surfacePlayerContactToleranceMeters;
}

void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool refitFootprint, bool allowNonBlockingGroundSample) noexcept {
    SurfaceVoxelColumn column{};
    if (relief != nullptr) {
        const glm::dvec3 direction = surfaceGroundDirection(explorer, radiusMeters);
        if (allowNonBlockingGroundSample && !refitFootprint) {
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const regionalCrustCascade::RegionalCascadeSamplingOptions nonBlockingOptions{
                .anchorDistanceMeters = 0.0,
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = true,
            };
            column = sampleSurfaceReliefWithHint(*relief, direction, hint, nullptr, &nonBlockingOptions, nullptr, true)
                         .column;
        } else {
            column = sampleSurfaceVoxelColumn(*relief, direction);
        }
    }
    double fitted = feetElevationMeters;
    if (refitFootprint && relief) {
        fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, *relief, feetElevationMeters);
    } else if (hasSurfaceGap(column) && fitted < column.ceilingLayer * surfaceVoxelHeightMeters) {
        fitted = std::min(fitted, highestFeetInGapMeters(column));
    }
    placeFeet(explorer, column, feetElevationMeters, fitted);
}

} // namespace derivean::engine::surfaceExplorer
