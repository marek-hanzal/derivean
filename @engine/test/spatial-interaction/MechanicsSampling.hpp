#pragma once

#include "matter-field/fn/MaterialField.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/remap/RotationReference.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdint>

namespace derivean::engine::test::interaction {
struct MechanicsMotionReading {
    double kineticJoules;
    world::Vector3Double angularMomentum;
};

// This five-node rule integrates quadratic traces over a tetrahedron. In barycentric coordinates the
// nodes reproduce the first and second moments of Powell and Abel, Eq. 3.3 (docs/credits.md).
// The controls call it only for positive constant density, so affine velocity gives a quadratic integrand.
inline MechanicsMotionReading measureMechanicsMotion(const world::MatterView& view, std::uint32_t point,
                                                     world::Vector3Double angularOrigin = {}) {
    const auto& extent = view->fields->extents.at(point);
    const auto center = spatialAccuracy::remap::centroid(extent);
    double summedEnergyDensity = 0;
    world::Vector3Double summedAngularMomentumDensity{};
    const auto accumulateNode = [&](world::Vector3Double position) {
        const auto sample = spatialAccuracy::fixtures::checked(
            world::sampleMaterialField(*view->fields, point, position), "read mechanics quadrature node");
        spatialAccuracy::fixtures::require(sample.velocityMetersPerSecond.has_value(),
                                           "mechanics quadrature node has no velocity");
        summedEnergyDensity += 0.5 * sample.densityKilogramsPerCubicMeter *
                               world::computeVectorLengthSquared(*sample.velocityMetersPerSecond);
        const auto angularDensity = world::computeCrossProduct(world::subtractVectors(position, angularOrigin),
                                                               sample.momentumKilogramMetersPerSecondPerCubicMeter);
        summedAngularMomentumDensity = world::addVectors(summedAngularMomentumDensity, angularDensity);
    };
    accumulateNode(center);
    for (const auto& corner : extent.cornersMeters) {
        accumulateNode(world::scaleVector(world::addVectors(center, corner), 0.5));
    }
    const double weightedVolume = spatialAccuracy::remap::simplexVolume(extent) / 5;
    return {weightedVolume * summedEnergyDensity, world::scaleVector(summedAngularMomentumDensity, weightedVolume)};
}
} // namespace derivean::engine::test::interaction
