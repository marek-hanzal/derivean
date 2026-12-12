#include "SimulationTestSupport.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Coordinates.hpp"

#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

using namespace world;

void checkClosure(int& failures, const WorldGrid& grid, const VolumePartition& partition,
                  const VolumeAddress& address) {
    Vector3Double closure{};
    double area = 0.;
    const auto parts = faceParts(grid, partition, address);
    bool reciprocal = parts.size() >= 6;
    for (const auto& part : parts) {
        area += part.areaSquareMeters;
        closure = addVectors(closure, part.outwardAreaVectorSquareMeters);
        reciprocal &= part.areaSquareMeters > 0.;
        if (!part.neighbor) {
            reciprocal &= address.block != centerBlock && part.side == 5 &&
                          volumeBounds(address).upper[2] == intervalCount(grid, address.block, 2);
            continue;
        }
        const auto opposite = faceParts(grid, partition, *part.neighbor);
        reciprocal &= std::ranges::count_if(opposite, [&](const FacePart& other) {
                          return other.neighbor == address && other.side == part.neighborSide &&
                                 other.neighborSide == part.side && other.areaSquareMeters == part.areaSquareMeters &&
                                 computeVectorLength(addVectors(other.outwardAreaVectorSquareMeters,
                                                                part.outwardAreaVectorSquareMeters)) == 0.;
                      }) == 1;
    }
    requireSimulationCondition(failures, reciprocal, "Every shared part has one exact reverse and positive area");
    requireSimulationNear(failures, "Closed surface integral of the unit normal", computeVectorLength(closure) / area,
                          0., 2.e-13, "");
}

void checkBall(int& failures, const WorldGrid& grid) {
    double total = 0.;
    const auto width = grid.panelWidth;
    for (std::uint32_t block = 0; block <= centerBlock; ++block) {
        for (std::uint32_t depth = 0; depth < intervalCount(grid, block, 2); ++depth) {
            for (std::uint32_t column = 0; column < width; ++column) {
                for (std::uint32_t row = 0; row < width; ++row) {
                    const VolumeAddress address{block, {column, row, depth}};
                    const double volume = volumeCubicMeters(grid, address);
                    requireSimulationCondition(failures, volume > 0., "Every volume including the origin is positive");
                    total += volume;
                    checkClosure(failures, grid, {}, address);
                }
            }
        }
    }
    const double analytic = 4. * std::numbers::pi * std::pow(grid.outerRadiusMeters, 3) / 3.;
    requireSimulationNear(failures, "Sphere including central block and clearance", total, analytic, analytic * 2.e-13,
                          "m³");
    for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
        const auto neighbors = surfaceNeighbors(grid, index);
        for (const auto neighbor : neighbors) {
            requireSimulationCondition(failures,
                                       neighbor != index && neighbor < grid.totalCellCount &&
                                           std::ranges::count(surfaceNeighbors(grid, neighbor), index) == 1,
                                       "Surface neighbors across all twelve seams");
        }
    }
}

void checkSubdivision(int& failures, const WorldGrid& grid, const VolumeAddress& parent) {
    VolumePartition partition;
    requireSimulationCondition(failures,
                               splitVolume(grid, partition, parent, Division::Horizontal) &&
                                   !splitVolume(grid, partition, parent, Division::Depth),
                               "A split consumes one leaf");
    double total = 0.;
    for (unsigned quadrant = 0; quadrant < 4; ++quadrant) {
        const auto column = childVolume(parent, Division::Horizontal, quadrant);
        requireSimulationCondition(failures, splitVolume(grid, partition, column, Division::Depth),
                                   "Independent depth cut");
        for (unsigned half = 0; half < 2; ++half) {
            const auto leaf = childVolume(column, Division::Depth, half);
            requireSimulationCondition(
                failures,
                leaf == childVolume(childVolume(parent, Division::Depth, half), Division::Horizontal, quadrant),
                "Horizontal and depth cuts commute");
            total += volumeCubicMeters(grid, leaf);
        }
    }
    const double original = volumeCubicMeters(grid, parent);
    for (unsigned half = 0; half < 2; ++half) {
        const auto slice = childVolume(parent, Division::Depth, half);
        double integrated = 0.;
        for (unsigned quadrant = 0; quadrant < 4; ++quadrant) {
            integrated += volumeCubicMeters(grid, childVolume(slice, Division::Horizontal, quadrant));
        }
        requireSimulationNear(failures, "Depth slice agrees with four horizontal cuts", volumeCubicMeters(grid, slice),
                              integrated, original * 2.e-13, "m³");
    }
    requireSimulationNear(failures, "Children partition parent", total, original, original * 2.e-13, "m³");
    for (const auto& face : faceParts(grid, {}, parent)) {
        if (!face.neighbor) {
            continue;
        }
        checkClosure(failures, grid, partition, *face.neighbor);
        double area = 0.;
        unsigned count = 0;
        for (const auto& part : faceParts(grid, partition, *face.neighbor)) {
            if (part.neighbor && baseVolume(*part.neighbor) == parent) {
                ++count;
                area += part.areaSquareMeters;
                checkClosure(failures, grid, partition, *part.neighbor);
            }
        }
        requireSimulationCondition(failures, count == 4, "Each neighbor sees four disjoint pieces");
        requireSimulationNear(failures, "Split face area", area, face.areaSquareMeters, face.areaSquareMeters * 2.e-13,
                              "m²");
    }
    for (unsigned quadrant = 0; quadrant < 4; ++quadrant) {
        const auto column = childVolume(parent, Division::Horizontal, quadrant);
        auto expected = partition;
        expected.erase(column);
        requireSimulationCondition(
            failures, coarsenAtLeaf(grid, partition, childVolume(column, Division::Depth, 1)) && partition == expected,
            "Merging a depth interval keeps all adjacent branches");
        if (quadrant < 3) {
            requireSimulationCondition(failures, !coarsenAtLeaf(grid, partition, column) && partition == expected,
                                       "A deeper sibling vetoes the entire merge");
        }
    }
    requireSimulationCondition(failures,
                               coarsenAtLeaf(grid, partition, childVolume(parent, Division::Horizontal, 3)) &&
                                   partition.empty() && !coarsenAtLeaf(grid, partition, parent),
                               "The original root has no parent");
}

void checkPointQueries(int& failures, const WorldGrid& grid) {
    const Vector3Double direction{1., 1., 1.};
    const auto outer = sampleVolume(grid, {}, direction, grid.planetRadiusMeters - grid.outerRadiusMeters);
    requireSimulationCondition(
        failures, outer && outer->address.block == 0 && outer->outerRadiusOnRayMeters == grid.outerRadiusMeters,
        "Three-panel corner and closed exterior boundary");
    const auto centre = sampleVolume(grid, {}, direction, grid.planetRadiusMeters);
    requireSimulationCondition(
        failures,
        centre && centre->address.block == centerBlock && centre->innerRadiusOnRayMeters == 0. &&
            sampleVolume(grid, {}, Vector3Double{-1., 0., 0.}, grid.planetRadiusMeters)->address == centre->address,
        "Origin has a unique address");
    requireSimulationCondition(
        failures,
        !sampleVolume(grid, {}, direction, grid.planetRadiusMeters + 1.) &&
            !sampleVolume(grid, {}, direction, grid.planetRadiusMeters - grid.outerRadiusMeters - 1.) &&
            !sampleVolume(grid, {}, direction, std::numeric_limits<double>::quiet_NaN()) &&
            !sampleVolume(grid, {}, {}, 0.),
        "Reject out-of-domain coordinates");
    VolumePartition partition;
    const auto probe = [&] {
        return sampleVolume(grid, partition, direction, 0.5);
    };
    for (unsigned level = 0; level < maximumRefinements; ++level) {
        for (const auto division : {Division::Depth, Division::Horizontal}) {
            const auto sample = probe();
            requireSimulationCondition(failures,
                                       sample && sample->volumeCubicMeters > 0. &&
                                           splitVolume(grid, partition, sample->address, division),
                                       "Refine a single point on a seam");
        }
    }
    const auto leaf = probe();
    requireSimulationCondition(
        failures, leaf && leaf->volumeCubicMeters > 0. && !splitVolume(grid, partition, leaf->address, Division::Depth),
        "Reject cuts beyond address precision");
    if (leaf) {
        checkClosure(failures, grid, partition, leaf->address);
    }
}

void checkBoundaryOwnership(int& failures) {
    for (const auto width : {standardPanelWidth, detailedPanelWidth}) {
        const auto grid = buildWorldGrid(
            width, std::array{3480000., 6707410.18290939, 6708910.18290939, 6710410.18290939}, 6708910.18290939);
        bool consistent = true;
        for (std::uint32_t column = 0; column < width; ++column) {
            const auto first = grid->cellDirections[column];
            VolumePartition partition;
            const auto parent = sampleVolume(*grid, partition, first, 750.);
            if (!parent || !splitVolume(*grid, partition, parent->address, Division::Horizontal)) {
                consistent = false;
                break;
            }
            const auto child = sampleVolume(*grid, partition, first, 750.);
            consistent &= child && child->address == childVolume(parent->address, Division::Horizontal, 3);
        }
        requireSimulationCondition(failures, consistent, "Exact cell centres belong to the upper child on both axes");
        const Vector3Double alongAxis{1., 0., 0.};
        const auto firstTransition =
            sampleVolume(*grid, {}, alongAxis, grid->planetRadiusMeters - grid->centerHalfWidthMeters);
        requireSimulationCondition(
            failures, firstTransition && firstTransition->address.block == 0 && firstTransition->address.root[2] == 0,
            "The central cube boundary belongs to its panel");
        if (firstTransition) {
            const auto next =
                sampleVolume(*grid, {}, alongAxis, grid->planetRadiusMeters - firstTransition->outerRadiusOnRayMeters);
            requireSimulationCondition(failures, next && next->address.root[2] == 1,
                                       "Reusing the reported ray boundary as depth selects the outward interval");
        }
        const auto ratio = std::nextafter(1., 2.);
        requireSimulationCondition(failures,
                                   dominantPanel({-1., 0., -ratio}) == 1 && dominantPanel({-1., 0., -1. - 1.e-12}) == 5,
                                   "Resolve seam roundoff in axis order without moving nearby points");
    }
}

} // namespace

int runWorldGeometryTests() {
    int failures = 0;
    const auto grid = buildWorldGrid(3, std::array{2., 3., 5.}, 3.);
    requireSimulationCondition(failures,
                               grid && !buildWorldGrid(0, std::array{2., 3.}, 3.) &&
                                   !buildWorldGrid(3, std::array{3., 2.}, 3.) &&
                                   !buildWorldGrid(3, std::array{2., 4.}, 3.),
                               "Strict ordered extents include the surface");
    if (!grid) {
        return failures;
    }
    checkBoundaryOwnership(failures);
    checkBall(failures, *grid);
    checkSubdivision(failures, *grid, {centerBlock, {2, 0, 2}});
    checkSubdivision(failures, *grid, {3, {0, 2, 0}});
    checkSubdivision(failures, *grid, {5, {2, 0, 3}});
    checkSubdivision(failures, *grid, columnAddress(*grid, grid->transitionIntervals, grid->totalCellCount - 1));
    checkPointQueries(failures, *grid);
    return failures;
}

} // namespace derivean::simulation::test
