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
    const auto rebuilt = gravity::gravityMechanics(*field);
    if (!rebuilt) {
        throw std::runtime_error(rebuilt.error());
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
    require(result.mechanics.field && result.mechanics.field->fields == committed && rebuilt->field == *field &&
                rebuilt->field != result.mechanics.field && rebuilt->field->fields == committed,
            "S05 must bind both independent fields to the committed S08 inventory");
    compareMechanics(result.mechanics, *rebuilt);
    std::printf("S08 independent S05 PASS | %zu volumes, %.17g J, %.6f s, all masses and mechanics bit-identical\n",
                rebuilt->volumes.size(), rebuilt->potentialEnergyJoules, elapsed.count());
}
} // namespace derivean::engine::test::seededStudy
