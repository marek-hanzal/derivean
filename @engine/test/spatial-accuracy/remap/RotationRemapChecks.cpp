#include "RemapControls.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RemapAssertions.hpp"
#include "RotationReference.hpp"
#include "ShiftedTetrahedra.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::remap {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;
using world::Vector3Double;

constexpr world::MaterialVolume whole{
    {Vector3Double{-0.75, -0.5, -0.25}, {2.25, -0.5, -0.25}, {-0.75, 1.5, -0.25}, {-0.75, -0.5, 0.75}}};
constexpr world::SpaceBox wholeBox{{-1, -1, -1}, {3, 2, 1}};
constexpr world::SpaceBox crop{{0.75, -1, -1}, {3, 2, 1}};

world::MaterialVolume localTip() {
    // Cutting at x = 0.75 leaves the half-scale simplex at the positive X corner.
    const auto tip = whole.cornersMeters[1];
    world::MaterialVolume result = whole;
    for (auto& corner : result.cornersMeters) {
        corner = world::scaleVector(world::addVectors(tip, corner), 0.5);
    }
    return result;
}

world::MatterView assembleRotation(const RotationFrame& frame, const world::MaterialVolume& planetExtent,
                                   world::SpaceBox coverage) {
    const auto extent = frame.localExtent(planetExtent);
    const auto center = centroid(extent);
    const auto volume = simplexVolume(extent);
    const auto gradients = rotationGradients(frame);
    // Affine density averaged over the simplex is its value at the centroid.
    const std::array inputs{world::MaterialPointInput{
        planetExtent,
        {{0, volume * (3 + center.coordinateX)}, {1, volume * (3 - center.coordinateX)}},
        volume * rotationEnergyDensity(center),
        frame.direction(world::scaleVector(rotationVelocity(center), rotationDensity * volume)),
        {gradients.begin(), gradients.end()}}};
    return checked(world::makeMatterView(inputs, 505, {coverage, 0.5, 8192}), "assemble rotating simplex");
}

void checkVolume(const world::MatterView& matter, const RotationFrame& frame, world::SpaceBox box,
                 const world::MaterialVolume& extent, Vector3Double origin) {
    const double volume = simplexVolume(extent);
    const auto center = centroid(extent);
    const auto expectedMomentum = world::scaleVector(rotationVelocity(center), rotationDensity * volume);
    const auto expectedAngular = angularMomentum(extent, origin, center, volume);
    const auto reading = checked(world::readVolume(matter, frame.box(box), frame.position(origin)), "rotation volume");
    require(reading.fields == matter->fields && reading.angularMomentum &&
                reading.angularMomentum->originMeters == frame.position(origin),
            "rotation volume had wrong authority");
    compare(reading.occupiedCubicMeters, volume, relativeTolerance * volume, "rotation occupied support (m³)");
    require(reading.components.size() == 2 && reading.components[0].component == 0 &&
                reading.components[1].component == 1,
            "rotation crop lost a component key");
    compare(reading.components[0].kilograms, volume * (3 + center.coordinateX), 6 * volume * relativeTolerance,
            "rotation first component (kg)");
    compare(reading.components[1].kilograms, volume * (3 - center.coordinateX), 6 * volume * relativeTolerance,
            "rotation second component (kg)");
    compare(reading.internalEnergyJoules, volume * rotationEnergyDensity(center), 12 * volume * relativeTolerance,
            "rotation internal energy (J)");
    const double tolerance = volume * relativeTolerance;
    compareVector(reading.momentumKilogramMetersPerSecond, frame.direction(expectedMomentum),
                  frame.direction({18 * tolerance, 27 * tolerance, 0}), "rotation linear momentum (kg m/s)");
    compareVector(reading.angularMomentum->kilogramMetersSquaredPerSecond, frame.direction(expectedAngular),
                  {80 * tolerance, 80 * tolerance, 80 * tolerance}, "rotation angular momentum (kg m²/s)");
}

world::MaterialFieldSample verifyPoint(const world::MatterView& matter, const RotationFrame& frame, Vector3Double local,
                                       std::size_t owner) {
    auto point = checked(world::readPosition(matter, frame.position(local)), "rotation quadrature point");
    require(point.fields == matter->fields && point.material && point.material->point == owner && point.sample &&
                point.sample->velocityMetersPerSecond,
            "interior rotation point has the wrong indexed owner");
    const auto& sample = *point.sample;
    compare(sample.densityKilogramsPerCubicMeter, rotationDensity, rotationDensity * relativeTolerance,
            "rotation density (kg/m³)");
    compareVector(*sample.velocityMetersPerSecond, frame.direction(rotationVelocity(local)),
                  frame.direction({3 * relativeTolerance, 4.5 * relativeTolerance, 0}), "rotation speed (m/s)");
    return *std::move(point.sample);
}

void checkOwnerBalances(const world::MatterView& matter, const RotationFrame& frame, Vector3Double angularOrigin,
                        double expectedKineticEnergy) {
    const auto expectedGradients = rotationGradients(frame);
    double kineticEnergy = 0;
    for (std::uint32_t owner = 0; owner < matter->fields->extents.size(); ++owner) {
        const auto extent = frame.localExtent(matter->fields->extents[owner]);
        const auto center = centroid(extent);
        const double volume = simplexVolume(extent);
        double summedKineticDensity = 0;
        Vector3Double summedAngularDensity{};
        const auto accumulatePoint = [&](Vector3Double local) {
            const auto sample = verifyPoint(matter, frame, local, owner);
            summedKineticDensity += 0.5 * sample.densityKilogramsPerCubicMeter *
                                    world::computeVectorLengthSquared(*sample.velocityMetersPerSecond);
            const auto arm = frame.direction(world::subtractVectors(local, angularOrigin));
            summedAngularDensity =
                world::addVectors(summedAngularDensity,
                                  world::computeCrossProduct(arm, sample.momentumKilogramMetersPerSecondPerCubicMeter));
        };
        // Equal weights at the centroid and four halfway-to-corner nodes reproduce all quadratic monomials.
        accumulatePoint(center);
        for (const auto& corner : extent.cornersMeters) {
            accumulatePoint(world::scaleVector(world::addVectors(center, corner), 0.5));
        }
        const double observed = volume * summedKineticDensity / 5;
        const double angularTolerance = 80 * volume * relativeTolerance;
        compareVector(world::scaleVector(summedAngularDensity, volume / 5),
                      frame.direction(angularMomentum(extent, angularOrigin, center, volume)),
                      {angularTolerance, angularTolerance, angularTolerance}, "owner angular momentum (kg m²/s)");
        const auto gradients = world::pointFieldGradients(*matter->fields, owner);
        require(gradients.size() == expectedGradients.size(), "rotating owner has the wrong number of gradients");
        for (const auto& gradient : expectedGradients) {
            require(world::fieldGradient(gradients, gradient.quantity, gradient.component) ==
                        gradient.derivativePerMeter,
                    "rotating owner has a changed affine coefficient");
        }
        double expectedDensity = world::computeVectorLengthSquared(rotationVelocity(center));
        for (const auto& corner : extent.cornersMeters) {
            expectedDensity +=
                world::computeVectorLengthSquared(rotationVelocity(world::subtractVectors(corner, center))) / 20;
        }
        const double expected = 0.5 * rotationDensity * volume * expectedDensity;
        compare(observed, expected, relativeTolerance * expected, "owner resolved kinetic energy (J)");
        const auto components = world::pointComponents(*matter->fields, owner);
        require(components.size() == 2 && components[0].component == 0 && components[1].component == 1,
                "rotating owner has the wrong component keys");
        compare(components[0].kilograms, volume * (3 + center.coordinateX),
                volume * rotationDensity * relativeTolerance, "owner first component (kg)");
        compare(components[1].kilograms, volume * (3 - center.coordinateX),
                volume * rotationDensity * relativeTolerance, "owner second component (kg)");
        compare(matter->fields->internalEnergyJoules[owner], volume * rotationEnergyDensity(center),
                volume * 12 * relativeTolerance, "owner internal energy (J)");
        compareVector(matter->fields->momentumKilogramMetersPerSecond[owner],
                      frame.direction(world::scaleVector(rotationVelocity(center), volume * rotationDensity)),
                      frame.direction({18 * volume * relativeTolerance, 27 * volume * relativeTolerance, 0}),
                      "owner linear momentum (kg m/s)");
        kineticEnergy += observed;
    }
    compare(kineticEnergy, expectedKineticEnergy, expectedKineticEnergy * relativeTolerance,
            "whole resolved kinetic energy (J)");
    std::printf("remap rotation | %zu owners, %.12g J resolved kinetic energy\n", matter->fields->extents.size(),
                kineticEnergy);
}
} // namespace

void checkRotation() {
    constexpr std::array selected{std::uint32_t{0}};
    constexpr Vector3Double shiftedLocalOrigin{0.25, -0.25, 1};
    for (const auto& frame : {RotationFrame{{}, false}, RotationFrame{{6'371'000, -2'352'000, 1'590'000}, true}}) {
        auto planetExtent = whole;
        for (auto& corner : planetExtent.cornersMeters) {
            corner = frame.position(corner);
        }
        const auto source = assembleRotation(frame, planetExtent, frame.box(wholeBox));
        world::MatterRefinementLimits limits;
        limits.angularMomentumOriginMeters = frame.position(shiftedLocalOrigin);
        const auto refined = checked(world::refineMatter(source, selected, limits), "split rotating simplex");
        require(refined.source == source && refined.matter->fields->extents.size() == 2, "rotation did not split once");
        for (const auto& matter : {source, refined.matter}) {
            checkVolume(matter, frame, wholeBox, whole, {});
            checkVolume(matter, frame, crop, localTip(), shiftedLocalOrigin);
            checkOwnerBalances(matter, frame, shiftedLocalOrigin, 5.85);
        }
    }

    // Keep the original binary64 corners so this body still has no bisectable edge.
    constexpr RotationFrame shiftedFrame{{0.6, 0.7, 0.8}, false};
    constexpr world::SpaceBox shiftedBox{{-1, -1, -1}, {1, 1, 1}};
    const auto shifted = assembleRotation(shiftedFrame, shiftedRegular, shiftedFrame.box(shiftedBox));
    world::MatterRefinementLimits limits;
    limits.angularMomentumOriginMeters = shiftedFrame.position(shiftedLocalOrigin);
    const auto refined = checked(world::refineMatter(shifted, selected, limits), "split the shifted rotating simplex");
    require(refined.source == shifted && refined.changes.size() == 1 &&
                refined.changes.front().childPoints.size() == 4 && refined.matter->fields->extents.size() == 4,
            "shifted rotation did not exercise the four-child split");
    for (const auto& matter : {shifted, refined.matter}) {
        checkVolume(matter, shiftedFrame, shiftedBox, shiftedFrame.localExtent(shiftedRegular), shiftedLocalOrigin);
        // The symmetric simplex has mass 2 kg and mean squared distance 0.10 m² from its spin axis.
        checkOwnerBalances(matter, shiftedFrame, shiftedLocalOrigin, 0.4);
    }
}
} // namespace derivean::engine::test::spatialAccuracy::remap
