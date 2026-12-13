#include "thermal-contact/fn/ThermalContacts.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planet {
namespace {

bool validShells(const world::WorldGrid& grid) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto columns = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth || !grid.transitionIntervals ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellPolygonCornerDirections.size() != columns || grid.cellAreasSquareMeters.size() != columns ||
        radii.size() < 3 || radii[radii.size() - 2] != grid.planetRadiusMeters ||
        radii.back() != grid.outerRadiusMeters) {
        return false;
    }
    double previous = 0.;
    for (double radius : radii) {
        if (!std::isfinite(radius) || radius <= previous) {
            return false;
        }
        previous = radius;
    }
    return true;
}

bool unitDirection(world::Vector3Double direction) {
    return std::abs(world::computeVectorLengthSquared(direction) - 1.) <= world::projectionRoundoff;
}

// Putman & Lin (2007), section 3. Panel sides follow great circles. A side
// between radii a and b has area angle * (b-a) * (a+b)/2. The same midpoint
// radius multiplies the center chord, so only thickness varies between shells.
double edgeAngleOverCenterChord(const world::WorldGrid& grid, std::uint32_t cell, std::uint32_t neighbor,
                                unsigned side) {
    // Low/high across, then low/high up. Grid corners wind from low across, low up.
    constexpr std::array<unsigned, 4> startCorner{3, 1, 0, 2};
    const auto& corners = grid.cellPolygonCornerDirections[cell];
    const auto start = startCorner[side];
    const double edgeChord =
        world::computeVectorLength(world::subtractVectors(corners[start], corners[(start + 1) % 4]));
    const double centerChord =
        world::computeVectorLength(world::subtractVectors(grid.cellDirections[cell], grid.cellDirections[neighbor]));
    return centerChord > 0. ? 2. * std::asin(0.5 * edgeChord) / centerChord : 0.;
}

} // namespace

std::optional<std::vector<ThermalContact>> thermalContacts(const world::WorldGrid& grid) {
    if (!validShells(grid)) {
        return std::nullopt;
    }
    const auto& radii = grid.sphericalRadiiMeters;
    const auto layers = radii.size() - 2;
    const auto columns = grid.totalCellCount;
    // Four sides shared in pairs per layer, plus one contact per internal sphere.
    const auto count = (3 * layers - 1) * columns;
    std::vector<ThermalContact> contacts;
    contacts.reserve(count);

    // Eymard, Gallouët & Herbin (2005), equation (6). On non-orthogonal
    // panel cells the center difference also samples tangential gradients.
    for (std::uint32_t cell = 0; cell < columns; ++cell) {
        if (!unitDirection(grid.cellDirections[cell]) ||
            !std::ranges::all_of(grid.cellPolygonCornerDirections[cell], unitDirection)) {
            return std::nullopt;
        }
        const double solidAngle =
            grid.cellAreasSquareMeters[cell] / (grid.planetRadiusMeters * grid.planetRadiusMeters);
        if (!std::isfinite(solidAngle) || solidAngle <= 0.) {
            return std::nullopt;
        }
        for (std::size_t layer = 1; layer < layers; ++layer) {
            // Difference of the two midpoints, retaining thin-shell precision.
            const double distanceMeters = 0.5 * (radii[layer + 1] - radii[layer - 1]);
            const auto second = layer * columns + cell;
            const double areaSquareMeters = solidAngle * radii[layer] * radii[layer];
            contacts.push_back({second - columns, second, areaSquareMeters / distanceMeters});
        }

        const auto neighbors = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < neighbors.size(); ++side) {
            const auto neighbor = neighbors[side];
            if (neighbor <= cell) {
                continue;
            }
            const double ratio = edgeAngleOverCenterChord(grid, cell, neighbor, side);
            for (std::size_t layer = 0; layer < layers; ++layer) {
                const auto offset = layer * columns;
                contacts.push_back({offset + cell, offset + neighbor, ratio * (radii[layer + 1] - radii[layer])});
            }
        }
    }
    if (contacts.size() != count || !std::ranges::all_of(contacts, [](const ThermalContact& contact) {
            return std::isfinite(contact.areaOverDistanceMeters) && contact.areaOverDistanceMeters > 0.;
        })) {
        return std::nullopt;
    }
    return contacts;
}

} // namespace derivean::simulation::planet
