#include "Gravity.hpp"
#include "Study.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <bit>
#include <chrono>
#include <cstdio>

namespace derivean::engine::test::seededStudy {
namespace {
namespace gravity = simulation::gravity;

bool identical(double left, double right) {
    return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
}

bool identical(world::Vector3Double left, world::Vector3Double right) {
    return identical(left.coordinateX, right.coordinateX) && identical(left.coordinateY, right.coordinateY) &&
           identical(left.coordinateZ, right.coordinateZ);
}

// Contrast independent S05 quadrature with the moving-source integral, using the
// compact-element budgets from docs/motion-gravity.md. Exact replay is checked separately.
void compareStatic(const gravity::GravityMechanics& current) {
    const auto reference = gravity::gravityMechanics(current.field);
    if (!reference) {
        throw std::runtime_error(reference.error());
    }
    const auto energy = reference->potentialEnergyJoules;
    compare(current.potentialEnergyJoules, energy, "S10 vs static S05 J", 5.e-6 * std::abs(energy));
    double maximumForce = 0;
    double maximumTorque = 0;
    for (std::size_t point = 0; point < current.volumes.size(); ++point) {
        const auto location = std::format("S10 vs static S05 point {}", point);
        const auto& expected = reference->volumes.at(point);
        const auto& actual = current.volumes[point];
        const double weight = computeVectorLength(expected.forceNewtons);
        double radius = 0;
        for (const auto& corner : current.field->fields->extents.at(point).cornersMeters) {
            radius = std::max(radius, computeVectorLength(subtractVectors(corner, expected.centroidMeters)));
        }
        const double force = computeVectorLength(subtractVectors(actual.forceNewtons, expected.forceNewtons));
        const double torque = computeVectorLength(
            subtractVectors(actual.torqueAboutCentroidNewtonMeters, expected.torqueAboutCentroidNewtonMeters));
        compare(force, 0, location + " force N", 2.e-4 * weight);
        compare(torque, 0, location + " torque N m", 1.e-4 * weight * radius);
        compare(actual.selfEnergyJoules, expected.selfEnergyJoules, location + " self J",
                2.e-14 * std::abs(expected.selfEnergyJoules));
        maximumForce = std::max(maximumForce, force / weight);
        maximumTorque = std::max(maximumTorque, torque / (weight * radius));
    }
    std::printf("S08 static S05 | binding %.12g relative, peak force %.12g relative, peak torque %.12g scaled\n",
                current.potentialEnergyJoules / energy - 1, maximumForce, maximumTorque);
}

} // namespace

void compareMechanics(const gravity::GravityMechanics& actual, const gravity::GravityMechanics& expected) {
    require(identical(actual.potentialEnergyJoules, expected.potentialEnergyJoules),
            std::format("S05 binding energy {:.17g} vs {:.17g} J", actual.potentialEnergyJoules,
                        expected.potentialEnergyJoules));
    require(actual.volumes.size() == expected.volumes.size() &&
                actual.field->massesKilograms.size() == expected.field->massesKilograms.size(),
            "S05 volume or mass count changed");
    for (std::size_t point = 0; point < actual.volumes.size(); ++point) {
        const auto& left = actual.volumes[point];
        const auto& right = expected.volumes[point];
        require(
            identical(actual.field->massesKilograms.at(point), expected.field->massesKilograms.at(point)) &&
                identical(left.centroidMeters, right.centroidMeters) &&
                identical(left.forceNewtons, right.forceNewtons) &&
                identical(left.meanAccelerationMetersPerSecondSquared, right.meanAccelerationMetersPerSecondSquared) &&
                identical(left.torqueAboutCentroidNewtonMeters, right.torqueAboutCentroidNewtonMeters) &&
                identical(left.selfEnergyJoules, right.selfEnergyJoules),
            std::format("S05 volume {} differs at binary64 precision", point));
    }
}

void compareGravity(const gravity::GravityMechanics& current, const gravity::GravityMechanics& baseline) {
    compareMechanics(current, baseline);
    const auto outer = world::volumeCentroid(current.field->fields->extents.back());
    for (auto position : {world::Vector3Double{}, outer, world::scaleVector(outer, 2.)}) {
        const auto before = gravity::gravityAt(baseline.field, position);
        const auto after = gravity::gravityAt(current.field, position);
        require(before && after &&
                    identical(before->accelerationMetersPerSecondSquared, after->accelerationMetersPerSecondSquared) &&
                    identical(before->potentialJoulesPerKilogram, after->potentialJoulesPerKilogram),
                std::format("S05 query changed at ({}, {}, {}) m", position.coordinateX, position.coordinateY,
                            position.coordinateZ));
    }
}

void checkReintegratedGravity(const Initialization& result) {
    const auto& committed = result.sample->matter->fields;
    const auto started = std::chrono::steady_clock::now();
    const auto rebuilt = simulation::motion::evaluateMotionGravity(committed);
    if (!rebuilt) {
        throw std::runtime_error(rebuilt.error().reason);
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
    const auto& mechanics = rebuilt->mechanics;
    require(result.mechanics.field && result.mechanics.field->fields == committed && mechanics.field &&
                mechanics.field != result.mechanics.field && mechanics.field->fields == committed,
            "S05 must bind both independent fields to the committed S08 inventory");
    compareMechanics(result.mechanics, mechanics);
    compareStatic(mechanics);
    std::printf("S08 fresh S10 gravity PASS | %zu volumes, %.17g J, %.6f s, all masses and mechanics bit-identical\n",
                mechanics.volumes.size(), mechanics.potentialEnergyJoules, elapsed.count());
}
} // namespace derivean::engine::test::seededStudy
