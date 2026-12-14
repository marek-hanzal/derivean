#include "LayerChecks.hpp"
#include "matter-sphere/fn/ClassifyTetrahedronInSphere.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
using Edge = std::array<std::size_t, 2>;
constexpr std::array<Edge, 6> edgeIndices{{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};

Vector3Double edgeVector(const world::MaterialVolume& volume, Edge edge) {
    return world::subtractVectors(volume.cornersMeters[edge[1]], volume.cornersMeters[edge[0]]);
}

// Eberly, §§2 and 4. A unit projection bounds distance from below, any corner pair from above.
void includePair(Clearance& result, const world::MaterialVolume& lower, const world::MaterialVolume& upper) {
    double largestSeparation = 0;
    const auto project = [&](Vector3Double direction) {
        const auto axis = world::normalizeVector(direction);
        double minimum = std::numeric_limits<double>::infinity();
        double maximum = -minimum;
        for (const auto& from : lower.cornersMeters) {
            for (const auto& to : upper.cornersMeters) {
                const double distance = world::computeDotProduct(world::subtractVectors(to, from), axis);
                minimum = std::min(minimum, distance);
                maximum = std::max(maximum, distance);
            }
        }
        largestSeparation = std::max({largestSeparation, minimum, -maximum});
    };
    for (const auto* volume : {&lower, &upper}) {
        for (const auto& plane : world::volumePlanes(*volume)) {
            project(plane.inward);
        }
    }
    for (const auto first : edgeIndices) {
        const auto direction = edgeVector(lower, first);
        for (const auto second : edgeIndices) {
            const auto across = edgeVector(upper, second);
            const auto normal = world::computeCrossProduct(direction, across);
            project(normal);
            const double squaredNormal = world::computeVectorLengthSquared(normal);
            if (squaredNormal > 0) {
                // A perpendicular connecting segment gives two interior witnesses on skew edges.
                const auto offset =
                    world::subtractVectors(upper.cornersMeters[second[0]], lower.cornersMeters[first[0]]);
                const auto parameter = [&](Vector3Double edge) {
                    return world::computeDotProduct(world::computeCrossProduct(offset, edge), normal) / squaredNormal;
                };
                const auto alongLower = parameter(across), alongUpper = parameter(direction);
                if (alongLower >= 0 && alongLower <= 1 && alongUpper >= 0 && alongUpper <= 1) {
                    const auto displacement =
                        world::addVectors(offset, world::subtractVectors(world::scaleVector(across, alongUpper),
                                                                         world::scaleVector(direction, alongLower)));
                    result.upperMeters = std::min(result.upperMeters, world::computeVectorLength(displacement));
                }
            }
        }
    }
    for (const auto& first : lower.cornersMeters) {
        for (const auto& second : upper.cornersMeters) {
            result.upperMeters =
                std::min(result.upperMeters, world::computeVectorLength(world::subtractVectors(first, second)));
        }
    }
    result.lowerMeters = std::min(result.lowerMeters, largestSeparation);
}
} // namespace

Clearance clearance(const world::MatterView& view) {
    const auto& extents = view->fields->extents;
    require(extents.size() == 12, "clearance requires two six-owner layers");
    Clearance result;
    for (std::size_t lower = 0; lower < 6; ++lower) {
        for (std::size_t upper = 6; upper < 12; ++upper) {
            includePair(result, extents[lower], extents[upper]);
        }
    }
    // A vertex near the other layer's face or edge can give a much tighter upper bound.
    const double radius = result.lowerMeters + rounding;
    require(std::isfinite(result.upperMeters), "invalid layer extent");
    require(result.lowerMeters <= result.upperMeters + rounding, "inconsistent distance bounds");
    if (radius < result.upperMeters) {
        for (std::size_t owner = 0; owner < 12; ++owner) {
            for (const auto& vertex : extents[owner].cornersMeters) {
                for (std::size_t other = 0; other < 12; ++other) {
                    if (layerOf(owner) != layerOf(other) &&
                        world::classifyTetrahedronInSphere(extents[other], vertex, radius) !=
                            world::SphereIntersection::separate) {
                        return {result.lowerMeters, radius};
                    }
                }
            }
        }
    }
    return result;
}
} // namespace derivean::simulation::test::motionReference::layers
