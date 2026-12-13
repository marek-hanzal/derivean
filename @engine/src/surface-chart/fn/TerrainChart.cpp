#include "surface-chart/fn/TerrainChart.hpp"

#include "planet/constant/PlanetConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceExplorer {
namespace {

// Address only the chart origin with the world's equiangular projection (Putman & Lin, §3.1).
// A panel centreline spans a quarter circumference. Odd width centres a chart on each pole and on
// the antimeridian. Keep these angular cuts fixed across radius changes. No terrain lives here.
constexpr auto quarterCircumferenceMeters = std::numbers::pi * simulation::planet::planetReferenceRadiusMeters / 2.;
constexpr auto panelWidth = (1U + static_cast<std::uint32_t>(quarterCircumferenceMeters / reanchorDistanceMeters)) | 1U;

// Project each chart's east axis onto the tangent plane at the player. The common projection
// lengths cancel in atan2. This is the change of steering basis at one point, without a turn.
double basisChangeRadians(glm::dvec3 fromEast, glm::dvec3 toEast, glm::dvec3 direction) noexcept {
    const auto south = glm::cross(toEast, direction);
    return std::atan2(glm::dot(fromEast, south), glm::dot(fromEast, glm::cross(direction, south)));
}

bool anchorAt(SurfaceExplorer& explorer, glm::dvec3 direction, double radiusMeters) noexcept {
    const world::Vector3Double point{direction.x, direction.y, direction.z};
    const auto panel = world::dominantPanel(point);
    const auto axes = world::frameAxes(panel);
    const double outward = world::projectAxis(point, axes[2]);
    const auto index = [&](int axis) {
        const double coordinate = world::angularIndex(world::projectAxis(point, axis) / outward, panelWidth);
        return std::min(static_cast<std::uint32_t>(coordinate), panelWidth - 1);
    };
    const auto column = index(axes[0]);
    const auto row = index(axes[1]);

    // Give each local square its own range of horizontal cell addresses on a 3 by 2 panel layout.
    constexpr auto stride = static_cast<std::uint32_t>(2. * reanchorDistanceMeters * surfaceCellsPerMeter);
    static_assert(3ULL * panelWidth * stride <= std::numeric_limits<std::uint32_t>::max());
    const auto origin = stride * glm::uvec2{column + (panel % 3) * panelWidth, row + (panel / 3) * panelWidth};
    if (explorer.terrainChartYawOffsetRadians && explorer.surfaceGridOriginCells == origin) {
        return false;
    }

    const auto center = world::panelDirection(panel, column + .5, row + .5, panelWidth);
    const auto anchor = placeSurfaceExplorer({center.coordinateX, center.coordinateY, center.coordinateZ});
    const double rotation = basisChangeRadians(explorer.east, anchor.east, direction);
    explorer.terrainChartYawOffsetRadians =
        std::remainder(explorer.terrainChartYawOffsetRadians.value_or(0.) + rotation, 2. * std::numbers::pi);
    explorer.chartMeters = (radiusMeters / glm::dot(direction, anchor.up)) *
                           glm::dvec2{glm::dot(direction, anchor.east), glm::dot(direction, anchor.south)};
    explorer.up = anchor.up;
    explorer.east = anchor.east;
    explorer.south = anchor.south;
    explorer.surfaceGridOriginCells = origin;
    return true;
}

} // namespace

bool alignTerrainChart(SurfaceExplorer& explorer, double radiusMeters) noexcept {
    return anchorAt(explorer, surfaceExplorerDirection(explorer, radiusMeters), radiusMeters);
}

SurfaceExplorer relocateOnTerrainChart(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                       double radiusMeters) noexcept {
    // A teleport preserves geographic bearing, including when the caller copies the raw control angles.
    const auto previous = surfaceExplorerDirection(current, radiusMeters);
    const auto geographic = placeSurfaceExplorer(previous);
    const auto rotation = basisChangeRadians(current.east, geographic.east, previous);
    auto destination = placeSurfaceExplorer(unitDirection);
    destination.yawRadians = current.yawRadians;
    destination.pitchRadians = current.pitchRadians;
    anchorAt(destination, destination.up, radiusMeters);
    destination.terrainChartYawOffsetRadians = std::remainder(
        *destination.terrainChartYawOffsetRadians + current.terrainChartYawOffsetRadians.value_or(0.) + rotation,
        2. * std::numbers::pi);
    return destination;
}

} // namespace derivean::engine::surfaceExplorer
