#pragma once

#include "mantle-circulation/fn/FaceNormalStencil.hpp"
#include "mantle-circulation/schema/CirculationScale.hpp"
#include "mantle-circulation/schema/MantleCirculationGeometry.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "world-face/fn/FaceParts.hpp"

#include <cmath>
#include <numbers>
#include <numeric>
#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] inline bool validCirculationGrid(const world::WorldGrid& grid) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto columns = grid.totalCellCount;
    if (grid.panelWidth == 0 || grid.panelWidth > world::planetPanelWidth || grid.transitionIntervals == 0 ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellAreasSquareMeters.size() != columns || grid.cellPolygonCornerDirections.size() != columns ||
        radii.size() < 3 || radii[radii.size() - 2] != grid.planetRadiusMeters ||
        radii.back() != grid.outerRadiusMeters) {
        return false;
    }
    double previousRadius = 0.;
    for (double radius : radii) {
        if (!(radius > previousRadius) || !std::isfinite(radius)) {
            return false;
        }
        previousRadius = radius;
    }
    for (std::size_t cell = 0; cell < columns; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        const double squaredLength = world::computeVectorLengthSquared(grid.cellDirections[cell]);
        if (!(area > 0.) || !std::isfinite(area) || !(std::abs(squaredLength - 1.) <= world::projectionRoundoff)) {
            return false;
        }
    }
    return true;
}

// Reference overturn on a spherical square of solid angle 4 pi / N.
// For panel half-angle a, spherical excess gives Omega = 4 asin(sin² a).
// Opposite cell centres span a normal chord 2 sin a, and the shared arc
// subtends 2 atan(sin a). Only the drag scale uses this equivalent square.
[[nodiscard]] inline CirculationScale circulationScale(std::uint32_t columns) {
    const double quarter = std::numbers::pi / columns;
    const double halfChord = std::sqrt(std::sin(quarter));
    return {quarter, 2. * halfChord, 2. * std::atan(halfChord)};
}

[[nodiscard]] inline double sideAreaFactor(const std::vector<double>& radii, std::size_t layer) {
    return std::midpoint(radii[layer], radii[layer + 1]) * (radii[layer + 1] - radii[layer]);
}

[[nodiscard]] inline std::vector<CirculationLayer> circulationLayers(const world::WorldGrid& grid,
                                                                     const CirculationScale& scale) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto count = radii.size() - 2;
    std::vector<CirculationLayer> layers;
    layers.reserve(count);
    for (std::size_t layer = 0; layer < count; ++layer) {
        const double thickness = radii[layer + 1] - radii[layer];
        const double radius = std::midpoint(radii[layer], radii[layer + 1]);
        // Interior sides serve two loops. Resolve shear across the narrower dimension.
        const double height = layer == 0 || layer + 1 == count ? thickness : 0.5 * thickness;
        const double area = scale.quarterSolidAngle * radii[layer] * radii[layer];
        layers.push_back(
            {0.5 * thickness, radius, height, std::min(height, scale.edgeAngle * radius), area, std::sqrt(area)});
    }
    return layers;
}

[[nodiscard]] inline std::optional<CirculationEdge> circulationEdge(const world::WorldGrid& grid,
                                                                    const MantleEdge& edge, const world::FacePart& face,
                                                                    const CirculationScale& scale) {
    const auto normal = world::scaleVector(face.outwardAreaVectorSquareMeters, 1. / face.areaSquareMeters);
    const auto firstStencil = faceNormalStencil(grid, edge.first, edge.firstSide);
    const auto secondStencil = faceNormalStencil(grid, edge.second, edge.secondSide);
    const auto projection = [&](std::uint32_t column) {
        return world::computeDotProduct(normal, grid.cellDirections[column]);
    };
    const double firstProjection = -sampleFaceNormal(firstStencil, projection);
    const double secondProjection = sampleFaceNormal(secondStencil, projection);
    if (!(firstProjection > 0. && secondProjection > 0.)) {
        return {};
    }
    const double edgeAngle = face.areaSquareMeters / sideAreaFactor(grid.sphericalRadiiMeters, 0);
    // Express the reference pressure loss per normal distance and per
    // unit edge width. For separation d and width w relative to the square,
    // a leg loses d (R Q/w + K Q|Q|/w²). This removes the panel metric
    // from mobility while keeping the actual pressure and volume rate.
    const double separation = (firstProjection + secondProjection) / scale.centerChord;
    const double widthRatio = edgeAngle / scale.edgeAngle;
    if (!(widthRatio > 0. && separation > 0.) || !std::isfinite(widthRatio) || !std::isfinite(separation)) {
        return {};
    }
    return CirculationEdge{firstStencil, secondStencil, firstProjection, secondProjection,
                           edgeAngle,    widthRatio,    separation};
}

// Build and verify the same directed sequence for both cached intervals and
// one-shot motion queries. The latter also need the faces for velocity.
[[nodiscard]] inline bool visitCirculationEdges(const world::WorldGrid& grid, const CirculationScale& scale,
                                                const auto& visitEdge, const auto& finishColumn) {
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto faces = world::faceParts(grid, {}, world::columnAddress(grid, grid.transitionIntervals, cell));
        if (faces.size() != 6) {
            return false;
        }
        for (unsigned side = 0; side < 4; ++side) {
            const auto& face = faces[side];
            if (face.side != side || !face.neighbor || face.neighborSide >= 4) {
                return false;
            }
            const auto& address = *face.neighbor;
            const auto neighbor = world::surfaceIndex(grid.panelWidth, address.block, address.root[0], address.root[1]);
            if (neighbor > cell) {
                const MantleEdge edge{cell, neighbor, side, face.neighborSide};
                const auto geometry = circulationEdge(grid, edge, face, scale);
                if (!geometry || !visitEdge(edge, *geometry)) {
                    return false;
                }
            }
        }
        // Every lower-numbered neighbor already contributed its tubes.
        if (!finishColumn(cell, faces)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
