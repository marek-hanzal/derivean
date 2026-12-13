#include "world-grid/fn/WorldGrid.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-vector/fn/SphericalArea.hpp"

#include <limits>

namespace derivean::world {
namespace {

constexpr std::uint32_t maximumTransitionIntervals = 21;

bool appendSurfaceCell(WorldGrid& grid, std::uint32_t panel, double column, double row) {
    const auto width = grid.panelWidth;
    const auto direction = panelDirection(panel, column + 0.5, row + 0.5, width);
    const std::array corners{panelDirection(panel, column, row, width), panelDirection(panel, column + 1, row, width),
                             panelDirection(panel, column + 1, row + 1, width),
                             panelDirection(panel, column, row + 1, width)};
    Vector3Double normal{};
    double angle = 0;
    for (unsigned corner = 0; corner < 4; ++corner) {
        const auto first = corners[corner], second = corners[(corner + 1) % 4];
        angle += computeSphericalTriangleSolidAngle(direction, first, second);
        normal = addVectors(normal, sphericalArcMoment(first, second));
    }
    const double area = angle * grid.planetRadiusMeters * grid.planetRadiusMeters;
    if (!std::isfinite(area) || area <= 0 || computeDotProduct(normal, direction) <= 0) {
        return false;
    }
    grid.cellDirections.push_back(direction);
    grid.cellPolygonCornerDirections.push_back(corners);
    grid.cellAreasSquareMeters.push_back(area);
    grid.cellNormalIntegrals.push_back(normal);
    grid.totalSurfaceAreaSquareMeters += area;
    return true;
}

} // namespace

std::shared_ptr<const WorldGrid> buildWorldGrid(std::uint32_t panelWidth, std::span<const double> sphericalRadiiMeters,
                                                double planetRadiusMeters) {
    if (panelWidth == 0 || panelWidth > planetPanelWidth || sphericalRadiiMeters.size() < 2 ||
        sphericalRadiiMeters.size() > std::numeric_limits<std::uint32_t>::max() - maximumTransitionIntervals ||
        std::ranges::find(sphericalRadiiMeters, planetRadiusMeters) == sphericalRadiiMeters.end()) {
        return {};
    }
    double previous = 0;
    for (double radius : sphericalRadiiMeters) {
        if (!std::isfinite(radius) || radius <= previous || !std::isfinite(radius * radius * radius) ||
            radius * radius * radius == 0) {
            return {};
        }
        previous = radius;
    }
    auto grid = std::make_shared<WorldGrid>();
    grid->panelWidth = panelWidth;
    grid->totalCellCount = surfaceCellCount(panelWidth);
    grid->planetRadiusMeters = planetRadiusMeters;
    grid->sphericalRadiiMeters.assign(sphericalRadiiMeters.begin(), sphericalRadiiMeters.end());
    grid->outerRadiusMeters = sphericalRadiiMeters.back();
    // Equal half-width and corner clearance keeps the transition strictly increasing along every ray.
    grid->centerHalfWidthMeters = sphericalRadiiMeters.front() / (1 + std::sqrt(3.));
    grid->transitionIntervals = std::min(panelWidth, maximumTransitionIntervals);
    grid->cellDirections.reserve(grid->totalCellCount);
    grid->cellAreasSquareMeters.reserve(grid->totalCellCount);
    grid->cellNormalIntegrals.reserve(grid->totalCellCount);
    grid->cellPolygonCornerDirections.reserve(grid->totalCellCount);
    for (std::uint32_t panel = 0; panel < centerBlock; ++panel) {
        for (std::uint32_t row = 0; row < panelWidth; ++row) {
            for (std::uint32_t column = 0; column < panelWidth; ++column) {
                if (!appendSurfaceCell(*grid, panel, column, row)) {
                    return {};
                }
            }
        }
    }
    grid->terrainStencil = buildTerrainStencil(*grid);
    return grid;
}

std::uint32_t locateSurfaceCell(const WorldGrid& grid, Vector3Double direction) noexcept {
    const auto panel = dominantPanel(direction);
    const auto axes = frameAxes(panel);
    const double largest = projectAxis(direction, axes[2]);
    if (!(largest > 0) || !std::isfinite(direction.coordinateX) || !std::isfinite(direction.coordinateY) ||
        !std::isfinite(direction.coordinateZ) || grid.panelWidth == 0) {
        return grid.totalCellCount;
    }
    const auto index = [&](int axis) {
        return std::min(
            static_cast<std::uint32_t>(angularIndex(projectAxis(direction, axis) / largest, grid.panelWidth)),
            grid.panelWidth - 1);
    };
    return surfaceIndex(grid.panelWidth, panel, index(axes[0]), index(axes[1]));
}

} // namespace derivean::world
