#include "motion-reference/SphereReading.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-reference/Compare.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "motion-reference/SphereConditions.hpp"

namespace derivean::simulation::test::motionReference {
namespace {
using Corners = std::array<world::Vector3Double, 4>;

// Read the S01 traces independently of the velocity reconstruction used to advance motion.
Corners readVelocities(const world::MaterialFields& fields, std::uint32_t point) {
    Corners velocities;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto sample = world::sampleMaterialField(fields, point, fields.extents[point].cornersMeters[corner]);
        if (!sample || !sample->velocityMetersPerSecond) {
            throw std::runtime_error("Missing material velocity on sphere point " + std::to_string(point));
        }
        // Affine traces are positive on the whole face if they are positive at its vertices.
        if (!(sample->internalEnergyJoulesPerCubicMeter > 0) ||
            !std::isfinite(sample->internalEnergyJoulesPerCubicMeter)) {
            throw std::runtime_error("Nonpositive or nonfinite gas energy at a corner of point " +
                                     std::to_string(point));
        }
        velocities[corner] = *sample->velocityMetersPerSecond;
    }
    return velocities;
}

// Differentiate the oriented determinant before taking its absolute value.
double volumeRateCubicMetersPerSecond(const Corners& positions, const Corners& velocities) {
    double rate = 0;
    for (std::size_t edge = 0; edge < 3; ++edge) {
        const auto first = subtractVectors(positions[(edge + 1) % 3 + 1], positions[0]);
        const auto second = subtractVectors(positions[(edge + 2) % 3 + 1], positions[0]);
        const auto change = subtractVectors(velocities[edge + 1], velocities[0]);
        rate += computeDotProduct(change, computeCrossProduct(first, second));
    }
    const auto normal =
        computeCrossProduct(subtractVectors(positions[2], positions[0]), subtractVectors(positions[3], positions[0]));
    return (computeDotProduct(subtractVectors(positions[1], positions[0]), normal) > 0 ? rate : -rate) / 6;
}

// Integrate affine velocity against uniform mass. Powell and Abel, Eq. 3.3 gives
// mean(f g) = mean(f) mean(g) + sum((f_i - mean(f)) (g_i - mean(g))) / 20.
void addMoments(SphereReading& reading, const Corners& positions, const Corners& velocities, double kilograms,
                world::CompensatedSum& kineticJoules) {
    const auto center = world::volumeCentroid({positions});
    const auto speed = world::volumeCentroid({velocities});
    const auto momentum = scaleVector(speed, kilograms);
    reading.centerMeters = addVectors(reading.centerMeters, scaleVector(center, kilograms / massKilograms));
    reading.momentumKilogramMetersPerSecond = addVectors(reading.momentumKilogramMetersPerSecond, momentum);
    auto moment = computeCrossProduct(center, momentum);
    double twiceKinetic = computeDotProduct(speed, momentum);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto residual = subtractVectors(velocities[corner], speed);
        twiceKinetic += kilograms / 20 * computeVectorLengthSquared(residual);
        const auto offset = subtractVectors(positions[corner], center);
        moment = addVectors(moment, scaleVector(computeCrossProduct(offset, residual), kilograms / 20));
    }
    reading.angularMomentumKilogramSquareMetersPerSecond =
        addVectors(reading.angularMomentumKilogramSquareMetersPerSecond, moment);
    accumulate(kineticJoules, twiceKinetic / 2);
}
} // namespace

SphereReading readSphere(const world::MaterialFields& initial, const motion::MotionResult& result, double seconds) {
    const auto& fields = *result.matter->fields;
    if (!result.mechanics.field || result.mechanics.field->fields != result.matter->fields ||
        fields.extents.size() != initial.extents.size() || fields.componentOffsets != initial.componentOffsets ||
        fields.components != initial.components || result.material.size() != fields.extents.size()) {
        throw std::runtime_error("Sphere changed its Lagrangian inventory or lost the endpoint gravity or gas");
    }
    SphereReading reading{};
    reading.seconds = seconds;
    world::CompensatedSum volume{}, volumeRate{}, internal{}, kinetic{};
    reading.cornerVelocitiesMetersPerSecond.reserve(fields.extents.size());
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        for (const auto& gradient : pointFieldGradients(fields, point)) {
            if (gradient.quantity == world::MaterialFieldQuantity::componentMass) {
                throw std::runtime_error("Uniform sphere element acquired a density gradient");
            }
        }
        const auto& extent = fields.extents[point];
        const auto& velocities = reading.cornerVelocitiesMetersPerSecond.emplace_back(readVelocities(fields, point));
        const double kilograms = fields.components.at(point).kilograms;
        addMoments(reading, extent.cornersMeters, velocities, kilograms, kinetic);
        accumulate(volume, materialVolumeCubicMeters(extent));
        accumulate(volumeRate, volumeRateCubicMetersPerSecond(extent.cornersMeters, velocities));
        accumulate(internal, fields.internalEnergyJoules.at(point));
        const double pressurePascals =
            (heatCapacityRatio - 1) * fields.internalEnergyJoules[point] / materialVolumeCubicMeters(extent);
        compare("endpoint gas pressure", result.material[point].pressurePascals, pressurePascals,
                1e-12 * pressurePascals, "Pa");
    }
    reading.radiusMeters = std::cbrt(3 * combined(volume) / (4 * std::numbers::pi));
    reading.speedMetersPerSecond =
        combined(volumeRate) / (4 * std::numbers::pi * reading.radiusMeters * reading.radiusMeters);
    reading.internalJoules = combined(internal);
    reading.kineticJoules = combined(kinetic);
    reading.potentialJoules = result.mechanics.potentialEnergyJoules;
    return reading;
}
} // namespace derivean::simulation::test::motionReference
