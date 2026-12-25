#include "surface-chart/fn/TerrainChart.hpp"

#include "surface-chart/fn/EquiangularChartAnchor.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceExplorer {
namespace {

// A panel centerline spans a quarter circumference. Odd width centers a chart on each pole and on the antimeridian.
// Dynamically scale panel width with actual planetary radius so super-Earths never clip or overflow uint32_t origins.
constexpr std::uint32_t chartCellOriginStride =
    static_cast<std::uint32_t>(2.0 * reanchorDistanceMeters * surfaceCellsPerMeter);
constexpr std::uint32_t maximumSafeChartPanelWidth =
    static_cast<std::uint32_t>(std::numeric_limits<std::uint32_t>::max() / (3ULL * chartCellOriginStride)) & ~1U;

[[nodiscard]] std::uint32_t computeChartPanelWidth(double radiusMeters) noexcept {
    const double safeRadiusMeters =
        (std::isfinite(radiusMeters) && radiusMeters > 1'000.0) ? radiusMeters : defaultPlanetReferenceRadiusMeters;
    const double quarterCircumferenceMeters = std::numbers::pi * safeRadiusMeters / 2.0;
    const double rawPanels = 1.0 + std::floor(quarterCircumferenceMeters / reanchorDistanceMeters);
    const std::uint32_t maxOddWidth = maximumSafeChartPanelWidth > 1U ? (maximumSafeChartPanelWidth - 1U) : 1U;
    const auto clampedPanels = static_cast<std::uint32_t>(std::clamp(rawPanels, 1.0, static_cast<double>(maxOddWidth)));
    return std::min(clampedPanels | 1U, maxOddWidth);
}

// Project each chart's east axis onto the tangent plane at the player. The common projection
// lengths cancel in atan2, giving the exact basis rotation without turning the view.
double basisChangeRadians(glm::dvec3 fromEast, glm::dvec3 toEast, glm::dvec3 direction) noexcept {
    const auto south = glm::cross(toEast, direction);
    return std::atan2(glm::dot(fromEast, south), glm::dot(fromEast, glm::cross(direction, south)));
}

bool anchorAt(SurfaceExplorer& explorer, glm::dvec3 direction, double radiusMeters, bool allowHysteresis) noexcept {
    const double safeRadiusMeters =
        (std::isfinite(radiusMeters) && radiusMeters > 1'000.0) ? radiusMeters : defaultPlanetReferenceRadiusMeters;
    const std::uint32_t chartPanelWidth = computeChartPanelWidth(safeRadiusMeters);
    if (allowHysteresis && explorer.terrainChartYawOffsetRadians && glm::dot(direction, explorer.up) > 0.5) {
        const double panelWidthMeters =
            (std::numbers::pi * safeRadiusMeters / 2.0) / static_cast<double>(chartPanelWidth);
        const double retentionHalfExtentMeters = (0.5 + 0.5 * chartReanchorHysteresisRatio) * panelWidthMeters;
        const double maximumChartOffsetMeters =
            std::max(std::abs(explorer.chartMeters.x), std::abs(explorer.chartMeters.y));
        if (maximumChartOffsetMeters <= retentionHalfExtentMeters) {
            return false;
        }
    }
    const core::Vector3Double point{direction.x, direction.y, direction.z};
    const auto panel = dominantEquiangularPanel(point);
    const auto axes = equiangularPanelAxes(panel);
    const double outward = projectSignedAxis(point, axes[2]);
    const auto index = [&](int axis) {
        const double coordinate = equiangularIndex(projectSignedAxis(point, axis) / outward, chartPanelWidth);
        return std::min(static_cast<std::uint32_t>(coordinate), chartPanelWidth - 1U);
    };
    const auto column = index(axes[0]);
    const auto row = index(axes[1]);

    // Give each local square its own range of horizontal cell addresses on a 3 by 2 panel layout.
    const auto origin = chartCellOriginStride *
                        glm::uvec2{column + (panel % 3U) * chartPanelWidth, row + (panel / 3U) * chartPanelWidth};
    if (explorer.terrainChartYawOffsetRadians && explorer.surfaceGridOriginCells == origin) {
        return false;
    }

    const auto center = equiangularPanelDirection(panel, column + 0.5, row + 0.5, chartPanelWidth);
    const auto anchor = placeSurfaceExplorer({center.coordinateX, center.coordinateY, center.coordinateZ});
    const double rotation = basisChangeRadians(explorer.east, anchor.east, direction);
    explorer.terrainChartYawOffsetRadians =
        std::remainder(explorer.terrainChartYawOffsetRadians.value_or(0.0) + rotation, 2.0 * std::numbers::pi);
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
    return anchorAt(explorer, surfaceExplorerDirection(explorer, radiusMeters), radiusMeters, true);
}

SurfaceExplorer relocateOnTerrainChart(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                       double radiusMeters) noexcept {
    // A teleport preserves geographic bearing across the sphere.
    const auto previous = surfaceExplorerDirection(current, radiusMeters);
    const auto geographic = placeSurfaceExplorer(previous);
    const auto rotation = basisChangeRadians(current.east, geographic.east, previous);
    auto destination = placeSurfaceExplorer(unitDirection);
    destination.yawRadians = current.yawRadians;
    destination.pitchRadians = current.pitchRadians;
    destination.flying = current.flying;
    anchorAt(destination, destination.up, radiusMeters, false);
    destination.terrainChartYawOffsetRadians = std::remainder(
        *destination.terrainChartYawOffsetRadians + current.terrainChartYawOffsetRadians.value_or(0.0) + rotation,
        2.0 * std::numbers::pi);
    return destination;
}

std::array<glm::dvec2, 2> computeChartSlideVelocities(const SurfaceExplorer& from, const SurfaceExplorer& to,
                                                      glm::dvec2 velocity) noexcept {
    const auto axes = [](glm::dvec3 up) {
        return equiangularPanelAxes(dominantEquiangularPanel({up.x, up.y, up.z}));
    };
    const auto axisVector = [](int axis) {
        glm::dvec3 vector{0.0};
        vector[std::abs(axis) - 1] = axis > 0 ? 1.0 : -1.0;
        return vector;
    };
    const auto slide = [&](glm::dvec3 normal) {
        const auto tangent = glm::normalize(glm::dvec2{glm::dot(normal, from.south), -glm::dot(normal, from.east)});
        return glm::dot(velocity, tangent) * tangent;
    };
    const auto first = axes(from.up);
    const auto last = axes(to.up);
    if (first != last) {
        return {slide(axisVector(first[2]) - axisVector(last[2])), glm::dvec2{0.0}};
    }
    const auto along = [&](int axis) {
        const auto parallel = axisVector(axis);
        const auto projected = [&](glm::dvec3 up) {
            return glm::normalize(up - glm::dot(up, parallel) * parallel);
        };
        return slide(projected(from.up) - projected(to.up));
    };
    return {from.surfaceGridOriginCells.x != to.surfaceGridOriginCells.x ? along(first[1]) : glm::dvec2{0.0},
            from.surfaceGridOriginCells.y != to.surfaceGridOriginCells.y ? along(first[0]) : glm::dvec2{0.0}};
}

} // namespace derivean::engine::surfaceExplorer
