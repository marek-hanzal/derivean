#include "RemapControls.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RemapAssertions.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>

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
constexpr double density = 6;
constexpr double angularSpeed = 2;

struct RotationFrame {
    Vector3Double center;
    bool cycleAxes;

    Vector3Double direction(Vector3Double local) const {
        return cycleAxes ? Vector3Double{local.coordinateZ, local.coordinateX, local.coordinateY} : local;
    }

    Vector3Double position(Vector3Double local) const {
        return world::addVectors(center, direction(local));
    }

    Vector3Double localPosition(Vector3Double planet) const {
        const auto displacement = world::subtractVectors(planet, center);
        return cycleAxes ? Vector3Double{displacement.coordinateY, displacement.coordinateZ, displacement.coordinateX}
                         : displacement;
    }

    world::SpaceBox box(world::SpaceBox local) const {
        return {position(local.lowerMeters), position(local.upperMeters)};
    }
};

Vector3Double velocity(Vector3Double local) {
    return {-angularSpeed * local.coordinateY, angularSpeed * local.coordinateX, 0};
}

double energyDensity(Vector3Double local) {
    return -8 + 4 * local.coordinateX + 2 * local.coordinateY;
}

world::MaterialVolume localTip() {
    // Cutting at x = 0.75 leaves the half-scale simplex at the positive X corner.
    const auto tip = whole.cornersMeters[1];
    world::MaterialVolume result = whole;
    for (auto& corner : result.cornersMeters) {
        corner = world::scaleVector(world::addVectors(tip, corner), 0.5);
    }
    return result;
}

world::MatterView assembleRotation(const RotationFrame& frame) {
    auto planetExtent = whole;
    for (auto& corner : planetExtent.cornersMeters) {
        corner = frame.position(corner);
    }
    using Quantity = world::MaterialFieldQuantity;
    // The test tetrahedron has unit volume and its centroid is the rotation center.
    const std::array inputs{world::MaterialPointInput{planetExtent,
                                                      {{0, 3}, {1, 3}},
                                                      energyDensity({}),
                                                      {},
                                                      {{Quantity::componentMass, 0, frame.direction({1, 0, 0})},
                                                       {Quantity::componentMass, 1, frame.direction({-1, 0, 0})},
                                                       {Quantity::internalEnergy, 0, frame.direction({4, 2, 0})},
                                                       {frame.cycleAxes ? Quantity::momentumY : Quantity::momentumX, 0,
                                                        frame.direction({0, -density * angularSpeed, 0})},
                                                       {frame.cycleAxes ? Quantity::momentumZ : Quantity::momentumY, 0,
                                                        frame.direction({density * angularSpeed, 0, 0})}}}};
    return checked(world::makeMatterView(inputs, 505, {frame.box(wholeBox), 0.5, 8192}), "assemble rotating simplex");
}

Vector3Double centroid(const world::MaterialVolume& extent) {
    Vector3Double center{};
    for (const auto& corner : extent.cornersMeters) {
        center = world::addVectors(center, world::scaleVector(corner, 0.25));
    }
    return center;
}

double simplexVolume(const world::MaterialVolume& extent) {
    const auto& corners = extent.cornersMeters;
    return std::abs(
               world::computeDotProduct(world::subtractVectors(corners[1], corners[0]),
                                        world::computeCrossProduct(world::subtractVectors(corners[2], corners[0]),
                                                                   world::subtractVectors(corners[3], corners[0])))) /
           6;
}

void checkVolume(const world::MatterView& matter, const RotationFrame& frame, world::SpaceBox box,
                 const world::MaterialVolume& extent, Vector3Double origin) {
    const double volume = simplexVolume(extent);
    const auto center = centroid(extent);
    const auto expectedMomentum = world::scaleVector(velocity(center), density * volume);
    auto expectedAngular = world::computeCrossProduct(world::subtractVectors(center, origin), expectedMomentum);
    // For a uniform simplex the covariance is the sum of outer products of centered
    // corners divided by 20. The clipped tip is independently constructed above.
    for (const auto& corner : extent.cornersMeters) {
        const auto offset = world::subtractVectors(corner, center);
        expectedAngular =
            world::addVectors(expectedAngular, world::scaleVector(world::computeCrossProduct(offset, velocity(offset)),
                                                                  density * volume / 20));
    }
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
    compare(reading.internalEnergyJoules, volume * energyDensity(center), 12 * volume * relativeTolerance,
            "rotation internal energy (J)");
    const double tolerance = volume * relativeTolerance;
    compareVector(reading.momentumKilogramMetersPerSecond, frame.direction(expectedMomentum),
                  frame.direction({18 * tolerance, 27 * tolerance, 0}), "rotation linear momentum (kg m/s)");
    compareVector(reading.angularMomentum->kilogramMetersSquaredPerSecond, frame.direction(expectedAngular),
                  {80 * tolerance, 80 * tolerance, 80 * tolerance}, "rotation angular momentum (kg m²/s)");
}

double verifyPoint(const world::MatterView& matter, const RotationFrame& frame, Vector3Double local,
                   std::size_t owner) {
    const auto point = checked(world::readPosition(matter, frame.position(local)), "rotation quadrature point");
    require(point.fields == matter->fields && point.material && point.material->point == owner && point.sample &&
                point.sample->velocityMetersPerSecond,
            "interior rotation point has the wrong indexed owner");
    const auto& sample = *point.sample;
    compare(sample.densityKilogramsPerCubicMeter, density, density * relativeTolerance, "rotation density (kg/m³)");
    compareVector(*sample.velocityMetersPerSecond, frame.direction(velocity(local)),
                  frame.direction({3 * relativeTolerance, 4.5 * relativeTolerance, 0}), "rotation speed (m/s)");
    return 0.5 * sample.densityKilogramsPerCubicMeter *
           world::computeVectorLengthSquared(*sample.velocityMetersPerSecond);
}

void checkKinetic(const world::MatterView& matter, const RotationFrame& frame) {
    double kineticEnergy = 0;
    for (std::size_t owner = 0; owner < matter->fields->extents.size(); ++owner) {
        auto extent = matter->fields->extents[owner];
        for (auto& corner : extent.cornersMeters) {
            corner = frame.localPosition(corner);
        }
        const auto center = centroid(extent);
        const double volume = simplexVolume(extent);
        // Equal weights at the centroid and four halfway-to-corner nodes reproduce all quadratic monomials.
        double summedDensity = verifyPoint(matter, frame, center, owner);
        for (const auto& corner : extent.cornersMeters) {
            summedDensity +=
                verifyPoint(matter, frame, world::scaleVector(world::addVectors(center, corner), 0.5), owner);
        }
        const double observed = volume * summedDensity / 5;
        double expectedDensity = world::computeVectorLengthSquared(velocity(center));
        for (const auto& corner : extent.cornersMeters) {
            expectedDensity += world::computeVectorLengthSquared(velocity(world::subtractVectors(corner, center))) / 20;
        }
        const double expected = 0.5 * density * volume * expectedDensity;
        compare(observed, expected, relativeTolerance * expected, "owner resolved kinetic energy (J)");
        const auto components = world::pointComponents(*matter->fields, owner);
        require(components.size() == 2 && components[0].component == 0 && components[1].component == 1,
                "rotating owner has the wrong component keys");
        compare(components[0].kilograms, volume * (3 + center.coordinateX), volume * density * relativeTolerance,
                "owner first component (kg)");
        compare(components[1].kilograms, volume * (3 - center.coordinateX), volume * density * relativeTolerance,
                "owner second component (kg)");
        compare(matter->fields->internalEnergyJoules[owner], volume * energyDensity(center),
                volume * 12 * relativeTolerance, "owner internal energy (J)");
        compareVector(matter->fields->momentumKilogramMetersPerSecond[owner],
                      frame.direction(world::scaleVector(velocity(center), volume * density)),
                      frame.direction({18 * volume * relativeTolerance, 27 * volume * relativeTolerance, 0}),
                      "owner linear momentum (kg m/s)");
        kineticEnergy += observed;
    }
    constexpr double wholeKineticJoules = 5.85;
    compare(kineticEnergy, wholeKineticJoules, wholeKineticJoules * relativeTolerance,
            "whole resolved kinetic energy (J)");
    std::printf("remap rotation | %zu owners, %.12g J resolved kinetic energy\n", matter->fields->extents.size(),
                kineticEnergy);
}
} // namespace

void checkRotation() {
    for (const auto& frame : {RotationFrame{{}, false}, RotationFrame{{6'371'000, -2'352'000, 1'590'000}, true}}) {
        const auto source = assembleRotation(frame);
        constexpr std::array selected{std::uint32_t{0}};
        constexpr Vector3Double shiftedLocalOrigin{0.25, -0.25, 1};
        world::MatterRefinementLimits limits;
        limits.angularMomentumOriginMeters = frame.position(shiftedLocalOrigin);
        const auto refined = checked(world::refineMatter(source, selected, limits), "split rotating simplex");
        require(refined.source == source && refined.matter->fields->extents.size() == 2, "rotation did not split once");
        for (const auto& matter : {source, refined.matter}) {
            checkVolume(matter, frame, wholeBox, whole, {});
            checkVolume(matter, frame, crop, localTip(), shiftedLocalOrigin);
            checkKinetic(matter, frame);
        }
    }
}
} // namespace derivean::engine::test::spatialAccuracy::remap
