#include "MechanicsMotion.hpp"

#include "MechanicsSampling.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/remap/RemapAssertions.hpp"
#include "spatial-accuracy/remap/RotationReference.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
using namespace spatialAccuracy::fixtures;
using spatialAccuracy::remap::centroid;
using spatialAccuracy::remap::compareVector;
using spatialAccuracy::remap::relativeTolerance;
using spatialAccuracy::remap::simplexVolume;
using world::Vector3Double;

constexpr double layerMassKilograms = 750;
constexpr double layerDensityKilogramsPerCubicMeter = 3000;
constexpr std::array layerEnergyJoules{2'000'000.0, 3'000'000.0};
constexpr std::array layerCenterHeightsMeters{-0.375, 0.375};
constexpr world::SpaceBox wholeRegion{{-0.5, -0.5, -0.5}, {0.5, 0.5, 0.5}};
constexpr double layerPolarInertiaKilogramMetersSquared = 125;
constexpr double relativeThermalTolerance = 128 * std::numeric_limits<double>::epsilon();

struct MotionCase {
    const char* name;
    std::array<Vector3Double, 2> layerVelocitiesMetersPerSecond;
    double angularSpeedRadiansPerSecond;
    Vector3Double wholeMomentumKilogramMetersPerSecond;
    Vector3Double wholeAngularMomentumKilogramMetersSquaredPerSecond;
    double wholeKineticJoules;
    double gapRateMetersPerSecond;
};

world::SpaceBox layerRegion(Vector3Double origin, std::size_t layer) {
    const double height = layerCenterHeightsMeters[layer];
    return {world::addVectors(origin, {-0.5, -0.5, height - 0.125}),
            world::addVectors(origin, {0.5, 0.5, height + 0.125})};
}

Vector3Double velocityAt(const MotionCase& motion, std::size_t layer, Vector3Double relativePosition) {
    return world::addVectors(motion.layerVelocitiesMetersPerSecond[layer],
                             {-motion.angularSpeedRadiansPerSecond * relativePosition.coordinateY,
                              motion.angularSpeedRadiansPerSecond * relativePosition.coordinateX, 0});
}

world::MatterView makeMotionLayers(const MotionCase& motion, Vector3Double origin) {
    std::vector<world::MaterialFieldGradient> gradients;
    if (motion.angularSpeedRadiansPerSecond != 0) {
        using Quantity = world::MaterialFieldQuantity;
        const double slope = layerDensityKilogramsPerCubicMeter * motion.angularSpeedRadiansPerSecond;
        gradients = {{Quantity::momentumX, 0, {0, -slope, 0}}, {Quantity::momentumY, 0, {slope, 0, 0}}};
    }
    std::vector<world::MaterialPointInput> bodies;
    for (std::size_t layer = 0; layer < layerCenterHeightsMeters.size(); ++layer) {
        appendBox(bodies, layerRegion(origin, layer), [&](const world::MaterialVolume& extent) {
            const double volume = simplexVolume(extent);
            const auto velocity = velocityAt(motion, layer, world::subtractVectors(centroid(extent), origin));
            return world::MaterialPointInput{extent,
                                             {{11, 2400 * volume}, {29, 600 * volume}},
                                             4 * layerEnergyJoules[layer] * volume,
                                             world::scaleVector(velocity, layerDensityKilogramsPerCubicMeter * volume),
                                             gradients};
        });
    }
    const world::SpaceBox coverage{world::addVectors(wholeRegion.lowerMeters, origin),
                                   world::addVectors(wholeRegion.upperMeters, origin)};
    return checked(world::makeMatterView(bodies, 474, {coverage, 0.5, 200}), "build the two 750 kg motion layers");
}

void checkMotionView(const world::MatterView& view, const MotionCase& motion, Vector3Double origin) {
    std::array<double, 2> layerKineticJoules{};
    for (std::uint32_t point = 0; point < view->fields->extents.size(); ++point) {
        const auto center = centroid(view->fields->extents[point]);
        const std::size_t layer = center.coordinateZ < origin.coordinateZ ? 0 : 1;
        layerKineticJoules[layer] += measureMechanicsMotion(view, point, origin).kineticJoules;
    }

    const double angularTolerance =
        relativeTolerance *
        (std::abs(motion.wholeAngularMomentumKilogramMetersSquaredPerSecond.coordinateY) +
         std::abs(motion.wholeAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ) +
         0.375 * layerMassKilograms * world::computeVectorLength(motion.layerVelocitiesMetersPerSecond[0]) +
         0.375 * layerMassKilograms * world::computeVectorLength(motion.layerVelocitiesMetersPerSecond[1]));
    std::array<double, 2> observedVerticalSpeed{};
    for (std::size_t layer = 0; layer < layerCenterHeightsMeters.size(); ++layer) {
        const auto layerReading =
            checked(world::readVolume(view, layerRegion(origin, layer), origin), "read layer balance");
        require(layerReading.fields == view->fields && layerReading.angularMomentum &&
                    layerReading.components.size() == 2 && layerReading.components[0].component == 11 &&
                    layerReading.components[1].component == 29,
                "motion layer lost the input field authority, stock or moment");
        compare(layerReading.occupiedCubicMeters, 0.25, relativeTolerance * 0.25, "layer occupied volume (m^3)");
        compare(layerReading.components[0].kilograms, 600, relativeTolerance * 600, "layer component 11 (kg)");
        compare(layerReading.components[1].kilograms, 150, relativeTolerance * 150, "layer component 29 (kg)");
        compare(layerReading.internalEnergyJoules, layerEnergyJoules[layer],
                relativeThermalTolerance * layerEnergyJoules[layer], "layer internal energy (J)");
        const auto momentum = world::scaleVector(motion.layerVelocitiesMetersPerSecond[layer], layerMassKilograms);
        const double rotationMomentumScale = layerMassKilograms * std::abs(motion.angularSpeedRadiansPerSecond) / 2;
        compareVector(
            layerReading.momentumKilogramMetersPerSecond, momentum,
            world::scaleVector({std::abs(momentum.coordinateX) + rotationMomentumScale,
                                std::abs(momentum.coordinateY) + rotationMomentumScale, std::abs(momentum.coordinateZ)},
                               relativeTolerance),
            "layer linear momentum (kg m/s)");
        // Uniform square layer: integral of x^2 + y^2 per unit mass is (1^2 + 1^2)/12 m^2.
        const double spin = layerPolarInertiaKilogramMetersSquared * motion.angularSpeedRadiansPerSecond;
        const auto moment = world::addVectors(
            world::computeCrossProduct({0, 0, layerCenterHeightsMeters[layer]}, momentum), {0, 0, spin});
        compareVector(layerReading.angularMomentum->kilogramMetersSquaredPerSecond, moment,
                      {angularTolerance, angularTolerance, angularTolerance}, "layer angular momentum (kg m^2/s)");
        const double kinetic = 0.5 * (world::computeDotProduct(momentum, motion.layerVelocitiesMetersPerSecond[layer]) +
                                      spin * motion.angularSpeedRadiansPerSecond);
        compare(layerKineticJoules[layer], kinetic, relativeTolerance * kinetic, "layer resolved kinetic energy (J)");

        const Vector3Double relativeProbe{0.25, -0.125, layerCenterHeightsMeters[layer]};
        const auto reading =
            checked(world::readPosition(view, world::addVectors(origin, relativeProbe)), "probe motion layer speed");
        require(reading.fields == view->fields && reading.sample && reading.sample->velocityMetersPerSecond,
                "test probe lost its velocity or source view");
        const auto speed = *reading.sample->velocityMetersPerSecond;
        const double speedTolerance = relativeTolerance * 8;
        compareVector(speed, velocityAt(motion, layer, relativeProbe), {speedTolerance, speedTolerance, speedTolerance},
                      "layer velocity (m/s)");
        observedVerticalSpeed[layer] = speed.coordinateZ;
    }

    const double gapCenterSpeed = observedVerticalSpeed[1] - observedVerticalSpeed[0];
    compare(gapCenterSpeed, motion.gapRateMetersPerSecond, relativeTolerance * 4, "predicted vacuum gap rate (m/s)");
    const double kineticJoules = layerKineticJoules[0] + layerKineticJoules[1];
    compare(kineticJoules, motion.wholeKineticJoules, relativeTolerance * motion.wholeKineticJoules,
            "whole resolved kinetic energy (J)");
    const auto whole = checked(world::readVolume(view, view->layout.coverage, origin), "read both moving layers");
    require(whole.angularMomentum.has_value(), "moving layers lost the whole angular balance");
    require(whole.components.size() == 2 && whole.components[0].component == 11 && whole.components[1].component == 29,
            "moving layers lost the whole component balance");
    compare(whole.components[0].kilograms, 1200, relativeTolerance * 1200, "whole component 11 (kg)");
    compare(whole.components[1].kilograms, 300, relativeTolerance * 300, "whole component 29 (kg)");
    compare(whole.occupiedCubicMeters, 0.5, relativeTolerance * 0.5, "both layers occupied volume (m^3)");
    compare(whole.internalEnergyJoules, 5'000'000, relativeThermalTolerance * 5'000'000, "whole internal energy (J)");
    constexpr double wholeMomentumTolerance = 15'000 * relativeTolerance;
    compareVector(whole.momentumKilogramMetersPerSecond, motion.wholeMomentumKilogramMetersPerSecond,
                  {wholeMomentumTolerance, wholeMomentumTolerance, wholeMomentumTolerance},
                  "whole linear momentum (kg m/s)");
    const auto observedMoment = whole.angularMomentum->kilogramMetersSquaredPerSecond;
    compareVector(observedMoment, motion.wholeAngularMomentumKilogramMetersSquaredPerSecond,
                  {angularTolerance, angularTolerance, angularTolerance}, "whole angular momentum (kg m^2/s)");
    std::printf(
        "layers %s | %zu volumes | gap rate %.12g m/s | K %.12g J | U %.12g J | L (%.12g, %.12g, %.12g) kg m^2/s\n",
        motion.name, view->fields->extents.size(), gapCenterSpeed, kineticJoules, whole.internalEnergyJoules,
        observedMoment.coordinateX, observedMoment.coordinateY, observedMoment.coordinateZ);
}
} // namespace

void checkMechanicsMotion() {
    // K and L follow the continuum forms of Peacock and Hadjiconstantinou, p. 6, and Peraire and Widnall, Eq. 2.
    // The closed references below use the S01 layers (#465), their 0.75 m separation and the S10 controls (#474).
    constexpr std::array cases{
        MotionCase{"opening", {{{0, 0, -2}, {0, 0, 2}}}, 0, {}, {}, 3000, 4},
        MotionCase{"closing", {{{0, 0, 2}, {0, 0, -2}}}, 0, {}, {}, 3000, -4},
        MotionCase{"positive tangential", {{{-2, 0, 0}, {2, 0, 0}}}, 0, {}, {0, 1125, 0}, 3000, 0},
        MotionCase{"negative tangential", {{{2, 0, 0}, {-2, 0, 0}}}, 0, {}, {0, -1125, 0}, 3000, 0},
        MotionCase{"translation", {{{3, -4, 1}, {3, -4, 1}}}, 0, {4500, -6000, 1500}, {}, 19'500, 0},
        MotionCase{"rotation", {{Vector3Double{}, {}}}, 4, {}, {0, 0, 1000}, 2000, 0},
        MotionCase{"translated rotation", {{{3, -4, 1}, {3, -4, 1}}}, 4, {4500, -6000, 1500}, {0, 0, 1000}, 21'500, 0}};
    constexpr Vector3Double origin{6'371'000.5, -2'352'000, 1'590'000};
    // Refine only the lower layer and then a child. This is a physical field remap through S09e, at the same time.
    constexpr std::size_t tetrahedraPerLayer = 6;
    for (const auto& motion : cases) {
        const auto coarse = makeMotionLayers(motion, origin);
        checkMotionView(coarse, motion, origin);
        std::vector<std::uint32_t> lowerOwners;
        std::size_t upperOwnerCount = 0;
        for (std::uint32_t owner = 0; owner < coarse->fields->extents.size(); ++owner) {
            const auto& corners = coarse->fields->extents[owner].cornersMeters;
            if (std::ranges::all_of(corners, [&](const auto& corner) {
                    return corner.coordinateZ < origin.coordinateZ;
                })) {
                lowerOwners.push_back(owner);
            } else {
                require(std::ranges::all_of(corners,
                                            [&](const auto& corner) {
                                                return corner.coordinateZ > origin.coordinateZ;
                                            }),
                        "a layer tetrahedron straddles the vacuum gap");
                ++upperOwnerCount;
            }
        }
        require(lowerOwners.size() == tetrahedraPerLayer && upperOwnerCount == tetrahedraPerLayer,
                "expected six distinct starting tetrahedra in each motion layer");
        const auto refined = checked(world::refineMatter(coarse, lowerOwners), "remap moving lower layer");
        require(!refined.changes.empty() && refined.changes.front().childPoints.size() > 0,
                "moving lower layer did not provide a child for a second remap");
        const auto firstChild = refined.changes.front().childPoints[0];
        const auto remapped =
            checked(world::refineMatter(refined.matter, std::array{firstChild}), "remap one moving child again");
        require(refined.source == coarse && remapped.source == refined.matter &&
                    remapped.matter->fields->revision == coarse->fields->revision &&
                    remapped.matter->fields->extents.size() > coarse->fields->extents.size(),
                "motion remap did not create an unpublished finer partition of the same view");
        checkMotionView(remapped.matter, motion, origin);
    }
}
} // namespace derivean::engine::test::interaction
