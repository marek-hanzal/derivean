#include "thermal-contact/fn/ThermalContacts.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet {
namespace {

bool validShells(const world::WorldGrid& grid) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto columns = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth || !grid.transitionIntervals ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellPolygonCornerDirections.size() != columns || grid.cellAreasSquareMeters.size() != columns ||
        radii.size() < 3 || radii.size() - 2 > std::numeric_limits<std::uint32_t>::max() / columns ||
        radii[radii.size() - 2] != grid.planetRadiusMeters || radii.back() != grid.outerRadiusMeters) {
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

using Neighbors = std::array<std::uint32_t, 4>;
using SideWeights = std::array<double, 4>;

// Choose the adjacent row or column toward the normal through the arc
// midpoint. Its transverse coordinate is zero in either panel's frame.
unsigned supportSide(const world::WorldGrid& grid, const Neighbors& neighbors, unsigned side,
                     world::Vector3Double tangent, double offset) {
    const unsigned lower = side < 2 ? 2 : 0;
    const auto along =
        world::subtractVectors(grid.cellDirections[neighbors[lower + 1]], grid.cellDirections[neighbors[lower]]);
    return lower + (offset * world::computeDotProduct(along, tangent) < 0.);
}

// Putman & Lin (2007), section 3. Sides follow great circles. Their area
// and the normal distance both scale with midpoint radius. Return the
// factor for unit thickness, shared by every layer in this column.
std::optional<ThermalContact> lateralContact(const world::WorldGrid& grid, std::uint32_t first, unsigned side,
                                             const std::vector<Neighbors>& neighbors,
                                             std::vector<SideWeights>& weights) {
    const auto second = neighbors[first][side];
    const auto& opposite = neighbors[second];
    const auto found = std::ranges::find(opposite, first);
    if (found == opposite.end()) {
        return std::nullopt;
    }
    const auto reverse = static_cast<unsigned>(found - opposite.begin());
    constexpr std::array<unsigned, 4> startCorner{3, 1, 0, 2};
    const auto& corners = grid.cellPolygonCornerDirections[first];
    const auto start = startCorner[side];
    const auto edge = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
    const auto tangent = world::normalizeVector(edge);
    const auto normal = world::normalizeVector(world::computeCrossProduct(edge, corners[start]));
    const auto& directions = grid.cellDirections;
    if (!(world::computeDotProduct(directions[first], normal) < 0. &&
          world::computeDotProduct(directions[second], normal) > 0.)) {
        return std::nullopt;
    }
    const auto chord = world::subtractVectors(directions[second], directions[first]);
    const double firstOffset = world::computeDotProduct(directions[first], tangent);
    const double secondOffset = world::computeDotProduct(directions[second], tangent);
    const auto firstSide = supportSide(grid, neighbors[first], side, tangent, firstOffset);
    const auto secondSide = supportSide(grid, opposite, reverse, tangent, secondOffset);
    const auto firstSupport = neighbors[first][firstSide];
    const auto secondSupport = opposite[secondSide];
    const auto firstStep = world::subtractVectors(directions[firstSupport], directions[first]);
    const auto secondStep = world::subtractVectors(directions[secondSupport], directions[second]);
    double firstFraction = 0.;
    double secondFraction = 0.;
    if (std::max(std::abs(firstOffset), std::abs(secondOffset)) > world::projectionRoundoff) {
        const auto panelSize = grid.panelWidth * grid.panelWidth;
        if (first / panelSize != second / panelSize) {
            // Mirror pairs on the join are already normal but displaced
            // along the edge. Interpolate both to its midpoint plane.
            const double firstSpan = world::computeDotProduct(firstStep, tangent);
            const double secondSpan = world::computeDotProduct(secondStep, tangent);
            if (firstSpan == 0. || secondSpan == 0.) {
                return std::nullopt;
            }
            firstFraction = -firstOffset / firstSpan;
            secondFraction = -secondOffset / secondSpan;
        } else {
            // Bonaventura & Della Rocca (2018), equation 12 motivates
            // removing the transverse slope. Our two fractions make
            // chord + secondFraction * secondStep - firstFraction * firstStep
            // parallel to the normal, exact for every Cartesian linear field.
            const auto determinant = [&](auto firstVector, auto secondVector) {
                return world::computeDotProduct(normal, world::computeCrossProduct(firstVector, secondVector));
            };
            const double divisor = determinant(firstStep, secondStep);
            if (divisor == 0.) {
                return std::nullopt;
            }
            firstFraction = determinant(chord, secondStep) / divisor;
            secondFraction = determinant(chord, firstStep) / divisor;
        }
    }
    const double separation = world::computeDotProduct(chord, normal) +
                              secondFraction * world::computeDotProduct(secondStep, normal) -
                              firstFraction * world::computeDotProduct(firstStep, normal);
    if (!(separation > 0. && firstFraction >= 0. && firstFraction < 1. && secondFraction >= 0. &&
          secondFraction < 1.)) {
        return std::nullopt;
    }
    const double ratio = 2. * std::asin(0.5 * world::computeVectorLength(edge)) / separation;
    // Each cell gains from both terms of the opposite sample but loses
    // a contribution from its own support cell. With uniform conductivity
    // and thickness, require a nonnegative net weight for each neighbor.
    weights[first][side] += ratio * (1. - secondFraction);
    weights[second][reverse] += ratio * (1. - firstFraction);
    weights[first][firstSide] -= ratio * firstFraction;
    weights[second][secondSide] -= ratio * secondFraction;
    return ThermalContact{first, second, firstSupport, secondSupport, ratio, firstFraction, secondFraction};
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

    std::vector<Neighbors> neighbors(columns);
    std::vector<SideWeights> weights(columns);
    for (std::uint32_t cell = 0; cell < columns; ++cell) {
        neighbors[cell] = world::surfaceNeighbors(grid, cell);
    }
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
        for (std::uint32_t layer = 1; layer < layers; ++layer) {
            // Eymard, Gallouët & Herbin (2005), equation 6. The radial
            // centers are orthogonal. Subtract radii before averaging.
            const double distanceMeters = 0.5 * (radii[layer + 1] - radii[layer - 1]);
            const auto second = layer * columns + cell;
            const double areaSquareMeters = solidAngle * radii[layer] * radii[layer];
            contacts.push_back({second - columns, second, second - columns, second, areaSquareMeters / distanceMeters});
        }

        for (unsigned side = 0; side < neighbors[cell].size(); ++side) {
            if (neighbors[cell][side] <= cell) {
                continue;
            }
            const auto face = lateralContact(grid, cell, side, neighbors, weights);
            if (!face) {
                return std::nullopt;
            }
            for (std::uint32_t layer = 0; layer < layers; ++layer) {
                const auto offset = layer * columns;
                contacts.push_back({offset + cell, offset + face->second, offset + face->firstSupport,
                                    offset + face->secondSupport,
                                    face->areaOverDistanceMeters * (radii[layer + 1] - radii[layer]),
                                    face->firstFraction, face->secondFraction});
            }
        }
    }
    for (const auto& row : weights) {
        if (!std::ranges::all_of(row, [](double weight) {
                return weight >= 0.;
            })) {
            return std::nullopt;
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
