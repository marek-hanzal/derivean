#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include <cmath>

namespace derivean::engine::planetDiagnostics {
namespace {
bool observe(MotionMaximum& maximum, std::size_t point, world::Vector3Double vector,
             std::optional<std::size_t> corner = {}) {
    const auto magnitude = std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
    if (!std::isfinite(magnitude)) {
        return false;
    }
    if ((point == 0 && corner.value_or(0) == 0) || magnitude > maximum.magnitude) {
        maximum = {point, vector, magnitude, corner};
    }
    return true;
}

bool hasSource(const planetRun::Snapshot& snapshot) {
    return snapshot.hasBoundMotion() && !snapshot.sample->matter->fields->extents.empty();
}

bool validWork(const simulation::motion::MotionWork& work) {
    return std::isfinite(work.pressureWorkJoules) && std::isfinite(work.gravityWorkJoules) &&
           world::finitePosition(work.pressureImpulseKilogramMetersPerSecond) &&
           world::finitePosition(work.gravityImpulseKilogramMetersPerSecond) &&
           world::finitePosition(work.gravityLoadImpulseKilogramMetersPerSecond);
}
} // namespace

std::expected<PlanetMotion, std::string_view> readPlanetMotion(const planetRun::Snapshot& snapshot) {
    if (!hasSource(snapshot)) {
        return std::unexpected("missingMotionReport");
    }
    const auto& fields = snapshot.sample->matter->fields;
    const auto count = fields->extents.size();
    const auto& gravity = snapshot.mechanics.field;
    if (!gravity || gravity->fields != fields || gravity->massesKilograms.size() != count ||
        fields->momentumKilogramMetersPerSecond.size() != count || snapshot.motion->acceleration.size() != count) {
        return std::unexpected("incompleteMotionColumns");
    }

    PlanetMotion result{};
    for (std::size_t point = 0; point < count; ++point) {
        const double mass = gravity->massesKilograms[point];
        if (!(mass > 0) || !std::isfinite(mass)) {
            return std::unexpected("invalidMotionMass");
        }
        // S01 stores the integral of momentum. This quotient remains the mass-weighted velocity
        // of the owner even with spatial gradients. Local velocity belongs to the XYZ probe.
        const auto momentum = fields->momentumKilogramMetersPerSecond[point];
        const world::Vector3Double velocity{momentum.coordinateX / mass, momentum.coordinateY / mass,
                                            momentum.coordinateZ / mass};
        const auto& [pressure, gravitational] = snapshot.motion->acceleration[point];
        if (!observe(result.meanVelocityMetersPerSecond, point, velocity) ||
            !observe(result.pressureAccelerationMetersPerSecondSquared, point, pressure) ||
            !observe(result.gravityAccelerationMetersPerSecondSquared, point, gravitational) ||
            !observe(result.resultantAccelerationMetersPerSecondSquared, point,
                     world::addVectors(pressure, gravitational))) {
            return std::unexpected("nonfiniteMotionMaximum");
        }
    }
    if (!world::hasMaterialFieldGradients(*fields)) {
        result.cornerVelocityMetersPerSecond = result.meanVelocityMetersPerSecond;
        result.cornerVelocityMetersPerSecond.corner = 0;
        return result;
    }
    const auto corners = simulation::motion::motionVelocities(*fields);
    if (!corners) {
        return std::unexpected("unavailableCornerVelocity");
    }
    for (std::size_t point = 0; point < count; ++point) {
        const auto& velocities = (*corners)[point];
        for (std::size_t corner = 0; corner < velocities.size(); ++corner) {
            if (!observe(result.cornerVelocityMetersPerSecond, point, velocities[corner], corner)) {
                return std::unexpected("nonfiniteCornerVelocity");
            }
        }
    }
    return result;
}

std::expected<simulation::time::ExactSeconds, std::string_view> readMotionDuration(
    const planetRun::Snapshot& snapshot) {
    if (!hasSource(snapshot) || !snapshot.lastInterval ||
        snapshot.lastInterval->after != planetRun::describeRevision(snapshot) || snapshot.motion->substeps == 0) {
        return std::unexpected("noConfirmedMotion");
    }
    const auto& report = *snapshot.motion;
    const auto& interval = *snapshot.lastInterval;
    auto duration = interval.after.time.elapsedSeconds - interval.before.time.elapsedSeconds;
    // The S03 publication checks exact adjacency and coverage. RecordMotion converts the whole root once.
    if (interval.before.runIdentity != snapshot.runIdentity || interval.before.time.mode != interval.after.time.mode ||
        duration <= 0 || !std::isfinite(report.elapsedSeconds) || !(report.elapsedSeconds > 0) ||
        report.elapsedSeconds != simulation::motion::motionDuration(duration) ||
        report.substeps != interval.counts.acceptedIntervals || !(report.shortestSubstepSeconds > 0) ||
        !(report.longestSubstepSeconds >= report.shortestSubstepSeconds) ||
        !(report.longestSubstepSeconds <= report.elapsedSeconds) || !(report.maximumRelativeError >= 0) ||
        !std::isfinite(report.maximumRelativeError)) {
        return std::unexpected("invalidMotionCoverage");
    }
    return duration;
}

std::expected<simulation::motion::MotionBalance, std::string_view> readMotionBalance(
    const planetRun::Snapshot& snapshot) {
    if (auto duration = readMotionDuration(snapshot); !duration) {
        return std::unexpected(duration.error());
    }
    const auto& balance = snapshot.motion->balance;
    if (!std::isfinite(balance.internalEnergyChangeJoules) || !std::isfinite(balance.kineticEnergyChangeJoules) ||
        !std::isfinite(balance.potentialEnergyChangeJoules) || !std::isfinite(balance.energyResidualJoules) ||
        !std::isfinite(balance.energyExchangeJoules) || !std::isfinite(balance.energyAllowanceJoules) ||
        !world::finitePosition(balance.momentumResidualKilogramMetersPerSecond) ||
        !world::finitePosition(balance.angularMomentumResidualKilogramSquareMetersPerSecond) ||
        !world::finitePosition(balance.centerOfMassResidualMeters)) {
        return std::unexpected("nonfiniteMotionBalance");
    }
    // With no work the balance law uses a storage bound specific to the two endpoints.
    const double exchange = balance.energyExchangeJoules;
    const double allowance = balance.energyAllowanceJoules;
    if (exchange < 0 || allowance < 0 ||
        (exchange > 0 && allowance != simulation::motion::MotionLimits{}.maximumRelativeError * exchange)) {
        return std::unexpected("invalidMotionEnergyAllowance");
    }
    if (std::abs(balance.energyResidualJoules) > allowance) {
        return std::unexpected("motionEnergyResidualExceeded");
    }
    // With unchanged supports both reductions use the same signed endpoint sums. A remap
    // starts the motion on different supports and has its own preceding conservation check.
    const auto& interval = *snapshot.lastInterval;
    if (!interval.counts.refinedParents && interval.endpointBalance) {
        const auto& endpoints = *interval.endpointBalance;
        if (balance.momentumResidualKilogramMetersPerSecond != endpoints.linearMomentumKilogramMetersPerSecond ||
            balance.angularMomentumResidualKilogramSquareMetersPerSecond !=
                endpoints.angularMomentumKilogramMetersSquaredPerSecond) {
            return std::unexpected("inconsistentMotionMomentum");
        }
    }
    return balance;
}

std::expected<simulation::motion::MotionWork, std::string_view> readOwnerWork(const planetRun::Snapshot& snapshot,
                                                                              std::size_t point) {
    if (auto duration = readMotionDuration(snapshot); !duration) {
        return std::unexpected(duration.error());
    }
    const auto& work = snapshot.motion->work;
    if (work.size() != snapshot.sample->matter->fields->extents.size() || point >= work.size()) {
        return std::unexpected("incompleteOwnerWork");
    }
    if (!validWork(work[point])) {
        return std::unexpected("nonfiniteOwnerWork");
    }
    return work[point];
}

std::expected<PlanetWork, std::string_view> readPlanetWork(const planetRun::Snapshot& snapshot) {
    if (auto duration = readMotionDuration(snapshot); !duration) {
        return std::unexpected(duration.error());
    }
    const auto& work = snapshot.motion->work;
    if (work.size() != snapshot.sample->matter->fields->extents.size()) {
        return std::unexpected("incompleteOwnerWork");
    }

    world::EndpointSum pressure;
    world::EndpointSum gravity;
    world::EndpointSum absolutePressure;
    world::EndpointSum absoluteGravity;
    detail::VectorSum<world::EndpointSum> pressureImpulse;
    detail::VectorSum<world::EndpointSum> gravityImpulse;
    detail::VectorSum<world::EndpointSum> gravityLoadImpulse;
    for (const auto& owner : work) {
        if (!validWork(owner)) {
            return std::unexpected("nonfiniteOwnerWork");
        }
        world::accumulate(pressure, owner.pressureWorkJoules);
        world::accumulate(gravity, owner.gravityWorkJoules);
        world::accumulate(absolutePressure, std::abs(owner.pressureWorkJoules));
        world::accumulate(absoluteGravity, std::abs(owner.gravityWorkJoules));
        detail::accumulateVector(pressureImpulse, owner.pressureImpulseKilogramMetersPerSecond, 1);
        detail::accumulateVector(gravityImpulse, owner.gravityImpulseKilogramMetersPerSecond, 1);
        detail::accumulateVector(gravityLoadImpulse, owner.gravityLoadImpulseKilogramMetersPerSecond, 1);
    }
    const PlanetWork result{{world::combined(pressure), world::combined(gravity),
                             detail::combinedVector(pressureImpulse), detail::combinedVector(gravityImpulse),
                             detail::combinedVector(gravityLoadImpulse)},
                            world::combined(absolutePressure),
                            world::combined(absoluteGravity)};
    if (!std::isfinite(result.absolutePressureWorkJoules) || !std::isfinite(result.absoluteGravityWorkJoules) ||
        !world::finitePosition(result.total.pressureImpulseKilogramMetersPerSecond) ||
        !world::finitePosition(result.total.gravityImpulseKilogramMetersPerSecond) ||
        !world::finitePosition(result.total.gravityLoadImpulseKilogramMetersPerSecond)) {
        return std::unexpected("nonfiniteTotalWork");
    }
    return result;
}
} // namespace derivean::engine::planetDiagnostics
