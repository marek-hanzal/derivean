#include "plate-contact/fn/PlateContact.hpp"

#include "world-grid/fn/Panel.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace derivean::simulation::planet {
namespace {

bool positiveFinite(double value) noexcept {
    return value > 0. && std::isfinite(value);
}

bool finiteVector(world::Vector3Double vector) noexcept {
    return std::isfinite(vector.coordinateX) && std::isfinite(vector.coordinateY) && std::isfinite(vector.coordinateZ);
}

bool unitDirection(world::Vector3Double vector) noexcept {
    return std::abs(world::computeVectorLengthSquared(vector) - 1.) <= world::projectionRoundoff;
}

bool sharedEndpoint(world::Vector3Double first, world::Vector3Double second) noexcept {
    // WorldGrid constructs identical endpoint coordinates on reversed panel axes.
    return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
           first.coordinateZ == second.coordinateZ && unitDirection(first);
}

bool validGeometry(const PlateContactGeometry& geometry) noexcept {
    const auto strike = world::computeCrossProduct(geometry.up, geometry.normal);
    const auto error = world::subtractVectors(strike, geometry.strike);
    return positiveFinite(geometry.lengthMeters) && positiveFinite(geometry.separationMeters) &&
           unitDirection(geometry.up) && unitDirection(geometry.normal) && unitDirection(geometry.strike) &&
           std::abs(world::computeDotProduct(geometry.up, geometry.normal)) <= world::projectionRoundoff &&
           world::computeVectorLengthSquared(error) <= world::projectionRoundoff * world::projectionRoundoff;
}

} // namespace

std::optional<PlateContactGeometry> plateContactGeometry(const world::WorldGrid& grid,
                                                         const MantleEdge& edge) noexcept {
    const auto columns = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth || !positiveFinite(grid.planetRadiusMeters) ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellPolygonCornerDirections.size() != columns || edge.first >= columns || edge.second >= columns ||
        edge.first == edge.second || edge.firstSide >= 4 || edge.secondSide >= 4) {
        return {};
    }

    // Follow the first polygon's positive winding. Its neighbour must traverse the arc in reverse.
    constexpr std::array<unsigned, 4> starts{3, 1, 0, 2};
    const auto start = starts[edge.firstSide];
    const auto opposite = starts[edge.secondSide];
    const auto& first = grid.cellPolygonCornerDirections[edge.first];
    const auto& second = grid.cellPolygonCornerDirections[edge.second];
    const auto from = first[start];
    const auto to = first[(start + 1) % 4];
    if (!sharedEndpoint(from, second[(opposite + 1) % 4]) || !sharedEndpoint(to, second[opposite])) {
        return {};
    }

    // The bisector points to the midpoint of the shorter great-circle arc.
    // The centre chord can be oblique to the wall, even within a single panel.
    const auto chord = world::subtractVectors(to, from);
    const auto up = world::normalizeVector(world::addVectors(from, to));
    const auto normal = world::normalizeVector(world::computeCrossProduct(chord, up));
    const auto strike = world::computeCrossProduct(up, normal);
    const auto firstCenter = grid.cellDirections[edge.first];
    const auto secondCenter = grid.cellDirections[edge.second];
    const double firstDistance = -world::computeDotProduct(firstCenter, normal);
    const double secondDistance = world::computeDotProduct(secondCenter, normal);
    if (!unitDirection(firstCenter) || !unitDirection(secondCenter) || !(firstDistance > 0. && secondDistance > 0.)) {
        return {};
    }

    const double angle = 2. * std::asin(0.5 * world::computeVectorLength(chord));
    const PlateContactGeometry geometry{up, normal, strike, grid.planetRadiusMeters * angle,
                                        grid.planetRadiusMeters * (firstDistance + secondDistance)};
    if (!validGeometry(geometry)) {
        return {};
    }
    return geometry;
}

PlateContactMotion plateContactMotion(const PlateContactGeometry& geometry,
                                      world::Vector3Double firstAngularVelocityRadiansPerSecond,
                                      world::Vector3Double secondAngularVelocityRadiansPerSecond, double radiusMeters) {
    if (!positiveFinite(radiusMeters) || !validGeometry(geometry) ||
        !finiteVector(firstAngularVelocityRadiansPerSecond) || !finiteVector(secondAngularVelocityRadiansPerSecond)) {
        throw std::invalid_argument("Invalid plate contact geometry, angular velocity or radius");
    }

    // Bogusz et al. (2014), equation 1, applied locally on each side at the same position.
    const auto positionMeters = world::scaleVector(geometry.up, radiusMeters);
    const auto first = world::computeCrossProduct(firstAngularVelocityRadiansPerSecond, positionMeters);
    const auto second = world::computeCrossProduct(secondAngularVelocityRadiansPerSecond, positionMeters);

    // Cancel common rotation before projection. By the scalar triple product,
    // (difference cross up) dot normal = difference dot strike, and up cross strike = -normal.
    const auto difference =
        world::subtractVectors(secondAngularVelocityRadiansPerSecond, firstAngularVelocityRadiansPerSecond);
    const double separation = radiusMeters * world::computeDotProduct(difference, geometry.strike);
    const double sliding = -radiusMeters * world::computeDotProduct(difference, geometry.normal);
    if (!finiteVector(first) || !finiteVector(second) || !std::isfinite(separation) || !std::isfinite(sliding)) {
        throw std::overflow_error("Unrepresentable plate contact velocity");
    }
    return {first, second, separation, sliding};
}

} // namespace derivean::simulation::planet
