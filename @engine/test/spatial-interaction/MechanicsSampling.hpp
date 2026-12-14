#pragma once

#include "matter-field/fn/MaterialField.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/remap/RotationReference.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdint>

namespace derivean::engine::test::interaction {
// This five-node rule integrates quadratic traces over a tetrahedron. In barycentric coordinates the
// nodes reproduce the first and second moments of Powell and Abel, Eq. 3.3 (docs/credits.md).
// The controls call it only for positive constant density, so affine velocity gives a quadratic integrand.
inline double measureMechanicsKineticEnergy(const world::MatterView& view, std::uint32_t point) {
    const auto& extent = view->fields->extents.at(point);
    const auto center = spatialAccuracy::remap::centroid(extent);
    const auto energyDensity = [&](world::Vector3Double position) {
        const auto sample = spatialAccuracy::fixtures::checked(
            world::sampleMaterialField(*view->fields, point, position), "read mechanics quadrature node");
        spatialAccuracy::fixtures::require(sample.velocityMetersPerSecond.has_value(),
                                           "mechanics quadrature node has no velocity");
        return 0.5 * sample.densityKilogramsPerCubicMeter *
               world::computeVectorLengthSquared(*sample.velocityMetersPerSecond);
    };
    double summedDensity = energyDensity(center);
    for (const auto& corner : extent.cornersMeters) {
        summedDensity += energyDensity(world::scaleVector(world::addVectors(center, corner), 0.5));
    }
    return spatialAccuracy::remap::simplexVolume(extent) * summedDensity / 5;
}
} // namespace derivean::engine::test::interaction
