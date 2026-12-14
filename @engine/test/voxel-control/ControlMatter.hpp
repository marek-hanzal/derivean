#pragma once

#include "matter/ControlVolumes.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <stdexcept>

namespace derivean::engine::test::voxelControl {
using simulation::test::ControlPoints;
using simulation::test::inclinedLayer;
using simulation::test::separatedLayers;

[[nodiscard]] inline world::MaterialPointInput uniformMatter(world::MaterialVolume extent, std::uint32_t component) {
    return {extent, {{component, 1000 * world::materialVolumeCubicMeters(extent)}}, 0, {}};
}

// Extrude the right triangle under Z = X by one metre in Y. Three tetrahedra tile the prism.
[[nodiscard]] inline ControlPoints slope() {
    constexpr world::Vector3Double lowerNear{0, 0, 0}, rightNear{1, 0, 0}, higherNear{1, 0, 1};
    constexpr world::Vector3Double lowerFar{0, 1, 0}, rightFar{1, 1, 0}, higherFar{1, 1, 1};
    return {uniformMatter({{lowerNear, rightNear, higherNear, higherFar}}, 0),
            uniformMatter({{lowerNear, rightNear, rightFar, higherFar}}, 0),
            uniformMatter({{lowerNear, lowerFar, rightFar, higherFar}}, 0)};
}

// The first voxel has a pure A top and B on its lower sides. Its neighbour is pure A.
// A mid-height split gives equal exposed A and B area after excluding the internal wall.
[[nodiscard]] inline ControlPoints textureMixture(bool equalAreas = false) {
    ControlPoints points;
    const auto append = [&](double left, double bottom, double top, std::uint32_t component) {
        simulation::test::appendLayer(
            points, left, 1,
            [=](double) {
                return bottom;
            },
            [=](double) {
                return top;
            },
            [=](world::MaterialVolume extent) {
                for (auto& corner : extent.cornersMeters) {
                    corner = world::scaleVector(corner, simulation::test::controlVoxelEdgeMeters);
                }
                return uniformMatter(extent, component);
            });
    };
    const double split = equalAreas ? 0.5 : 0.875;
    append(0, 0, split, 1);
    append(0, split, 1, 0);
    append(1, 0, 1, 0);
    return points;
}

[[nodiscard]] inline world::MatterView commit(ControlPoints points, world::Vector3Double translationMeters = {}) {
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = world::addVectors(corner, translationMeters);
        }
    }
    const world::SpatialLayout layout{
        {world::addVectors({-8, -8, -8}, translationMeters), world::addVectors({8, 8, 8}, translationMeters)},
        simulation::test::controlLayout.cellWidthMeters,
        simulation::test::controlLayout.maximumReferences};
    world::MatterView current;
    if (const auto accepted = simulation::commitMatter(current, points, layout); !accepted) {
        throw std::runtime_error(accepted.error());
    }
    return current;
}
} // namespace derivean::engine::test::voxelControl
