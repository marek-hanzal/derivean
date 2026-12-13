#include "surface-strain/fn/SurfaceStrain.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "surface-strain/fn/StrainWeights.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-vector/fn/GeographicTangents.hpp"
#include "world-volume/fn/SectorVolume.hpp"

namespace derivean::simulation::planet {
namespace {

constexpr std::array<unsigned, 4> firstCorner{3, 1, 0, 2};

bool sameVertex(world::Vector3Double first, world::Vector3Double second) {
    return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
           first.coordinateZ == second.coordinateZ &&
           std::abs(world::computeVectorLengthSquared(first) - 1.) <= world::projectionRoundoff;
}

bool validNetwork(const world::WorldGrid& grid, const MantleNetwork& network) {
    const auto columns = grid.totalCellCount;
    const auto& radii = grid.sphericalRadiiMeters;
    if (grid.panelWidth < 2 || grid.panelWidth > world::planetPanelWidth || !grid.transitionIntervals ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellPolygonCornerDirections.size() != columns || radii.size() != mantleLayers + 2 ||
        !(radii[mantleLayers - 1] > 0. && radii[mantleLayers - 1] < grid.planetRadiusMeters) ||
        radii[mantleLayers] != grid.planetRadiusMeters || !std::isfinite(grid.planetRadiusMeters) ||
        network.edgeBySide.size() != columns || network.edges.size() != 2 * columns ||
        network.faces.size() != (3 * mantleLayers - 1) * columns || !(network.densityKilogramsPerCubicMeter > 0.)) {
        return false;
    }
    const auto firstStock = (mantleLayers - 1) * columns;
    const auto firstWall = (mantleLayers - 1) * network.edges.size();
    for (std::size_t index = 0; index < network.edges.size(); ++index) {
        const auto [first, second, firstSide, secondSide] = network.edges[index];
        const auto& face = network.faces[firstWall + index];
        if (first >= second || second >= columns || firstSide >= 4 || secondSide >= 4 ||
            face.first != firstStock + first || face.second != firstStock + second ||
            network.edgeBySide[first][firstSide] != index || network.edgeBySide[second][secondSide] != index) {
            return false;
        }
        // WorldGrid shares the exact endpoints, in reverse order even across a panel seam.
        const auto& from = grid.cellPolygonCornerDirections[first];
        const auto& to = grid.cellPolygonCornerDirections[second];
        const auto start = firstCorner[firstSide];
        const auto reverse = firstCorner[secondSide];
        if (!sameVertex(from[start], to[(reverse + 1) % 4]) || !sameVertex(from[(start + 1) % 4], to[reverse])) {
            return false;
        }
    }
    return true;
}

// Collect each transverse wall once, even at three-panel corners. Side
// numbers refer to the neighbour's own axes after crossing a panel seam.
bool gatherWalls(const world::WorldGrid& grid, const MantleNetwork& network, std::uint32_t cell,
                 SurfaceStrainStencil& stencil, unsigned& count) {
    stencil.neighbors = world::surfaceNeighbors(grid, cell);
    const auto& local = network.edgeBySide[cell];
    std::ranges::copy(local, stencil.edges.begin());
    count = local.size();
    for (unsigned side = 0; side < local.size(); ++side) {
        const auto& edge = network.edges[local[side]];
        const auto neighbor = stencil.neighbors[side];
        if (neighbor != (edge.first == cell ? edge.second : edge.first)) {
            return false;
        }
        const auto reverse = edge.first == cell ? edge.secondSide : edge.firstSide;
        const auto transverse = reverse < 2 ? 2u : 0u;
        for (auto across : {transverse, transverse + 1}) {
            const auto candidate = network.edgeBySide[neighbor][across];
            const auto end = stencil.edges.begin() + count;
            if (std::find(stencil.edges.begin(), end, candidate) == end) {
                stencil.edges[count++] = candidate;
            }
        }
    }
    return true;
}

// Fit height differences to the projected centre chords. The two columns
// here are metres east and north. Boyd & Vandenberghe (2018), equation 12.8.
bool prepareGradient(const world::WorldGrid& grid, SurfaceStrainStencil& stencil) {
    std::array<double, 4> east{}, north{};
    double eastSquared = 0., northSquared = 0., product = 0.;
    for (unsigned side = 0; side < stencil.neighbors.size(); ++side) {
        const auto chord = world::subtractVectors(grid.cellDirections[stencil.neighbors[side]], stencil.up);
        east[side] = grid.planetRadiusMeters * world::computeDotProduct(chord, stencil.east);
        north[side] = grid.planetRadiusMeters * world::computeDotProduct(chord, stencil.north);
        eastSquared += east[side] * east[side];
        northSquared += north[side] * north[side];
        product += east[side] * north[side];
    }
    const double determinant = eastSquared * northSquared - product * product;
    if (!(determinant > 0.) || !std::isfinite(determinant)) {
        return false;
    }
    for (unsigned side = 0; side < stencil.neighbors.size(); ++side) {
        stencil.gradientPerMeter[side] = world::addVectors(
            world::scaleVector(stencil.east, (northSquared * east[side] - product * north[side]) / determinant),
            world::scaleVector(stencil.north, (eastSquared * north[side] - product * east[side]) / determinant));
    }
    return true;
}

// At radius r and unit direction s, use r times (rotation cross s + the
// tangent projection of strain times s). The symmetric tensor annihilates
// the central radial direction. On a great-circle wall the normal is fixed
// and perpendicular to s. Integrating s over the arc gives exactly the
// chord length times the unit midpoint. Integrating r times r dr gives
// the radial sector factor. No small-angle approximation on a panel join.
bool prepareWalls(const world::WorldGrid& grid, const MantleNetwork& network, double massPerSteradian,
                  SurfaceStrainStencil& stencil, unsigned count) {
    strain::WallProjections projections{};
    std::array<double, strain::maximumWalls> inverseMass{};
    const double width = grid.panelWidth;
    const strain::Projection scale{1., 1., width, width, width, width};
    for (unsigned wall = 0; wall < count; ++wall) {
        const auto& edge = network.edges[stencil.edges[wall]];
        const auto& corners = grid.cellPolygonCornerDirections[edge.first];
        const auto start = firstCorner[edge.firstSide];
        const auto& first = corners[start];
        const auto& second = corners[(start + 1) % 4];
        const auto chord = world::subtractVectors(second, first);
        const auto normal = world::normalizeVector(world::computeCrossProduct(chord, first));
        const auto midpoint = world::normalizeVector(world::addVectors(first, second));
        const double length = world::computeVectorLength(chord);
        const double angle = 2. * std::asin(0.5 * length);
        if (!(angle > 0.) || !(world::computeDotProduct(normal, grid.cellDirections[edge.first]) < 0.) ||
            !(world::computeDotProduct(normal, grid.cellDirections[edge.second]) > 0.)) {
            return false;
        }
        // Fit arc averages. Rotation and tensor columns use the same planetary frame.
        const auto average = world::scaleVector(midpoint, length / angle);
        const auto moment = world::computeCrossProduct(average, normal);
        const double normalEast = world::computeDotProduct(normal, stencil.east);
        const double normalNorth = world::computeDotProduct(normal, stencil.north);
        const double east = world::computeDotProduct(average, stencil.east);
        const double north = world::computeDotProduct(average, stencil.north);
        auto& projection = projections[wall];
        projection = {world::computeDotProduct(moment, stencil.east),
                      world::computeDotProduct(moment, stencil.north),
                      world::computeDotProduct(moment, stencil.up),
                      normalEast * east,
                      normalNorth * north,
                      normalEast * north + normalNorth * east};
        for (unsigned component = 0; component < projection.size(); ++component) {
            projection[component] *= scale[component];
        }
        inverseMass[wall] = 1. / (massPerSteradian * angle);
    }
    return strain::fitWalls(projections, count, inverseMass, scale, stencil.weightsPerKilogram);
}

} // namespace

std::shared_ptr<const SurfaceStrainGeometry> prepareSurfaceStrain(const world::WorldGrid& grid,
                                                                  const MantleNetwork& network) {
    if (!validNetwork(grid, network)) {
        return {};
    }
    const double massPerSteradian =
        network.densityKilogramsPerCubicMeter *
        world::sectorVolumeCubicMeters(1., grid.sphericalRadiiMeters[mantleLayers - 1], grid.planetRadiusMeters);
    if (!(massPerSteradian > 0.) || !std::isfinite(massPerSteradian)) {
        return {};
    }
    auto geometry = std::make_shared<SurfaceStrainGeometry>();
    geometry->radiusMeters = grid.planetRadiusMeters;
    geometry->stencils.resize(grid.totalCellCount);
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        auto& stencil = geometry->stencils[cell];
        stencil.up = grid.cellDirections[cell];
        world::computeGeographicEastNorthTangents(stencil.up, stencil.east, stencil.north);
        unsigned count{};
        if (!(std::abs(world::computeVectorLengthSquared(stencil.up) - 1.) <= world::projectionRoundoff) ||
            !gatherWalls(grid, network, cell, stencil, count) || !prepareGradient(grid, stencil) ||
            !prepareWalls(grid, network, massPerSteradian, stencil, count)) {
            return {};
        }
    }
    return geometry;
}

} // namespace derivean::simulation::planet
