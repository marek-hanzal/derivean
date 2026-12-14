#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-diagnostics/fn/SumVector.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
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
    return snapshot.sample && snapshot.sample->matter && snapshot.sample->matter->fields &&
           !snapshot.sample->matter->fields->extents.empty() && snapshot.motion;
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

std::expected<PlanetWork, std::string_view> readPlanetWork(const planetRun::Snapshot& snapshot) {
    if (!hasSource(snapshot) || !snapshot.lastInterval ||
        snapshot.lastInterval->after != planetRun::describeRevision(snapshot) || snapshot.motion->substeps == 0) {
        return std::unexpected("noConfirmedMotion");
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
    for (const auto& owner : work) {
        if (!std::isfinite(owner.pressureWorkJoules) || !std::isfinite(owner.gravityWorkJoules) ||
            !world::finitePosition(owner.pressureImpulseKilogramMetersPerSecond) ||
            !world::finitePosition(owner.gravityImpulseKilogramMetersPerSecond)) {
            return std::unexpected("nonfiniteOwnerWork");
        }
        world::accumulate(pressure, owner.pressureWorkJoules);
        world::accumulate(gravity, owner.gravityWorkJoules);
        world::accumulate(absolutePressure, std::abs(owner.pressureWorkJoules));
        world::accumulate(absoluteGravity, std::abs(owner.gravityWorkJoules));
        detail::accumulateVector(pressureImpulse, owner.pressureImpulseKilogramMetersPerSecond, 1);
        detail::accumulateVector(gravityImpulse, owner.gravityImpulseKilogramMetersPerSecond, 1);
    }
    const PlanetWork result{{world::combined(pressure), world::combined(gravity),
                             detail::combinedVector(pressureImpulse), detail::combinedVector(gravityImpulse)},
                            world::combined(absolutePressure),
                            world::combined(absoluteGravity)};
    if (!std::isfinite(result.absolutePressureWorkJoules) || !std::isfinite(result.absoluteGravityWorkJoules) ||
        !world::finitePosition(result.total.pressureImpulseKilogramMetersPerSecond) ||
        !world::finitePosition(result.total.gravityImpulseKilogramMetersPerSecond)) {
        return std::unexpected("nonfiniteTotalWork");
    }
    return result;
}
} // namespace derivean::engine::planetDiagnostics
