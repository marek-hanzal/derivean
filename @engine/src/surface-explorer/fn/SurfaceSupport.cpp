#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "world-grid/fn/Panel.hpp"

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
    // A round trip through planet coordinates can straddle an exact voxel cut. Use the same
    // half-open convention and roundoff budget as the world grid, leaving the feet untouched.
    const auto index = [&](double coordinate) {
        const double cut = std::round(coordinate);
        const double uncertainty = world::projectionRoundoff * radiusMeters * surfaceCellsPerMeter;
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

// A tangent within Jolt's penetration tolerance must not turn a wall into a new support.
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

// No time passes at rebasing or terrain publication. Intersect the free vertical intervals at fixed
// chart coordinates. A roof excludes feet strictly between its underside minus the character
// clearance and its top. Touching either face is allowed.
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
        // Keep the existing rounded edge contact if only distant geometry changed.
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
    // The occupied roof is at least one layer thick. Compare against its underside so a
    // sub-millimetre separation error on the upper face cannot switch the player to the floor.
    explorer.insideSurfaceGap = hasSurfaceGap(column) && feetMeters < column.ceilingLayer * surfaceVoxelHeightMeters;
    explorer.altitudeMeters = std::max(0.0, feetMeters - supportMeters(column, explorer.insideSurfaceGap));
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
    if (hasDetailedTerrain(&relief)) {
        alignTerrainChart(explorer, radiusMeters);
    }
    const auto column = sampleSurfaceVoxelColumn(relief, surfaceGroundDirection(explorer, radiusMeters));
    double landing = surfaceVoxelColumnElevationMeters(column);
    visitFootprint(explorer, radiusMeters, relief, [&](glm::dvec3, const SurfaceVoxelColumn& neighbor) {
        landing = std::max(landing, surfaceVoxelColumnElevationMeters(neighbor));
    });
    explorer.radialVelocityMetersPerSecond = 0.0;
    setFeet(explorer, column, landing);
}

void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next) noexcept {
    const auto before = sampleSurfaceVoxelColumn(previous, surfaceGroundDirection(explorer, radiusMeters));
    const bool chartChanged = hasDetailedTerrain(&next) && alignTerrainChart(explorer, radiusMeters);
    const auto after = sampleSurfaceVoxelColumn(next, surfaceGroundDirection(explorer, radiusMeters));
    const double feet = supportMeters(before, explorer.insideSurfaceGap) + explorer.altitudeMeters;
    const bool grounded =
        !explorer.flying && explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    // Keep an existing deck while it fits. A new overhang may enclose the player in formerly open air.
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
    }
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
                         double feetElevationMeters, bool refitFootprint) noexcept {
    const auto column = relief ? sampleSurfaceVoxelColumn(*relief, surfaceGroundDirection(explorer, radiusMeters))
                               : SurfaceVoxelColumn{};
    double fitted = feetElevationMeters;
    if (refitFootprint && relief) {
        fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, *relief, feetElevationMeters);
    } else if (hasSurfaceGap(column) && fitted < column.ceilingLayer * surfaceVoxelHeightMeters) {
        // The swept contact permits a small penetration. Keep the published head on the free side.
        fitted = std::min(fitted, highestFeetInGapMeters(column));
    }
    placeFeet(explorer, column, feetElevationMeters, fitted);
}

} // namespace derivean::engine::surfaceExplorer
