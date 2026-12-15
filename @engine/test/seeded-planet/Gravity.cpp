#include "Gravity.hpp"
#include "Study.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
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
    const auto field = gravity::assembleGravityField(committed);
    if (!field) {
        throw std::runtime_error(field.error());
    }
    const auto rebuilt = gravity::gravityMechanicsWithDiagnostics(*field);
    if (!rebuilt) {
        throw std::runtime_error(rebuilt.error().reason);
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
    const auto& mechanics = *rebuilt;
    require(result.mechanics.field && result.mechanics.field->fields == committed && mechanics.field &&
                mechanics.field != result.mechanics.field && mechanics.field->fields == committed,
            "S05 must bind both independent fields to the committed S08 inventory");
    compareMechanics(result.mechanics, mechanics);
    std::printf("S08 fresh S05 gravity PASS | %zu volumes, %.17g J, %.6f s, all masses and mechanics bit-identical\n",
                mechanics.volumes.size(), mechanics.potentialEnergyJoules, elapsed.count());
}
} // namespace derivean::engine::test::seededStudy
