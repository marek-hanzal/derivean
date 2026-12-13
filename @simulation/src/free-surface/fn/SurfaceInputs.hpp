#pragma once

#include "free-surface/fn/FreeSurface.hpp"

#include <array>
#include <cmath>
#include <functional>

namespace derivean::simulation::planet {

inline constexpr std::size_t surfaceLoadLayers = 4;

[[nodiscard]] inline bool positiveFinite(double value) {
    return value > 0. && std::isfinite(value);
}

[[nodiscard]] inline bool sharedSurfaceStorage(std::span<const double> first, std::span<const double> second) {
    const std::less<const double*> before;
    return before(first.data(), second.data() + second.size()) && before(second.data(), first.data() + first.size());
}

[[nodiscard]] inline bool validSurfaceInputs(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                             std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                                             std::span<const SurfaceExchange> columns,
                                             std::span<const double> signedMassKilograms) {
    const auto count = grid.totalCellCount;
    const auto& radii = grid.sphericalRadiiMeters;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        count != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != count ||
        grid.cellPolygonCornerDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        heightMeters.size() != count || columns.size() != count || edges.size() != 2 * count ||
        signedMassKilograms.size() != edges.size() || sharedSurfaceStorage(heightMeters, signedMassKilograms) ||
        !positiveFinite(densityKilogramsPerCubicMeter) || radii.size() != surfaceLoadLayers + 2 ||
        radii[surfaceLoadLayers] != grid.planetRadiusMeters || radii.back() != grid.outerRadiusMeters) {
        return false;
    }
    double previousRadius = 0.;
    for (double boundary : radii) {
        if (!(boundary > previousRadius) || !std::isfinite(boundary)) {
            return false;
        }
        previousRadius = boundary;
    }
    return true;
}

[[nodiscard]] inline bool validSurfaceColumn(const world::WorldGrid& grid, std::size_t cell, double heightMeters) {
    const double current = grid.planetRadiusMeters + heightMeters;
    return positiveFinite(grid.cellAreasSquareMeters[cell]) &&
           current > grid.sphericalRadiiMeters[surfaceLoadLayers - 1] && current < grid.outerRadiusMeters;
}

inline constexpr std::array<unsigned, 4> surfaceStartCorner{3, 1, 0, 2};

[[nodiscard]] inline bool validSurfaceEdge(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                                           std::size_t index) {
    const auto& edge = edges[index];
    if (edge.first >= edge.second || edge.second >= grid.totalCellCount || edge.firstSide >= 4 ||
        edge.secondSide >= 4 ||
        (index && 4 * edge.first + edge.firstSide <= 4 * edges[index - 1].first + edges[index - 1].firstSide)) {
        return false;
    }
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = surfaceStartCorner[edge.firstSide];
    const auto& opposite = grid.cellPolygonCornerDirections[edge.second];
    const auto reverse = surfaceStartCorner[edge.secondSide];
    // Panel corner coordinates are shared exactly, including on rotated joins.
    const auto samePoint = [](const auto& first, const auto& second) {
        return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
               first.coordinateZ == second.coordinateZ;
    };
    return samePoint(corners[start], opposite[(reverse + 1) % 4]) &&
           samePoint(corners[(start + 1) % 4], opposite[reverse]);
}

} // namespace derivean::simulation::planet
