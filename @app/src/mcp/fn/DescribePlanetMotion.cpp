#include "mcp/fn/DescribePlanetMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "planet-diagnostics/fn/ReadPlanetMotion.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include <cmath>

namespace derivean::application {
namespace {
using engine::planetDiagnostics::MotionMaximum;
using engine::planetRun::Snapshot;
using nlohmann::json;

json describeMaximum(const MotionMaximum& maximum, const world::MaterialFields& fields) {
    json data{{"point", maximum.point},
              {"centroidMeters", coordinates(world::volumeCentroid(fields.extents.at(maximum.point)))},
              {"vector", coordinates(maximum.vector)},
              {"magnitude", maximum.magnitude}};
    if (maximum.corner) {
        data["corner"] = *maximum.corner;
        data["cornerMeters"] = coordinates(fields.extents.at(maximum.point).cornersMeters.at(*maximum.corner));
    }
    return data;
}

json describeDisplacement(const engine::planetInterval::CommittedInterval& interval) {
    const auto& displacement = interval.maximumCornerDisplacement;
    if (!displacement) {
        return unavailableDiagnostic("noMatchedCorners");
    }
    return {{"availability", "available"},
            {"point", displacement->point},
            {"corner", displacement->corner},
            {"startMeters", coordinates(displacement->startMeters)},
            {"endMeters", coordinates(displacement->endMeters)},
            {"distanceMeters", displacement->distanceMeters}};
}

json describeIntegrals(const simulation::motion::MotionWork& work) {
    return {{"availability", "available"},
            {"pressureWorkJoules", work.pressureWorkJoules},
            {"gravityWorkJoules", work.gravityWorkJoules},
            {"pressureImpulseKilogramMetersPerSecond", coordinates(work.pressureImpulseKilogramMetersPerSecond)},
            {"gravityImpulseKilogramMetersPerSecond", coordinates(work.gravityImpulseKilogramMetersPerSecond)}};
}

json describeWork(const Snapshot& snapshot) {
    const auto work = engine::planetDiagnostics::readPlanetWork(snapshot);
    if (!work) {
        return unavailableDiagnostic(work.error());
    }
    auto data = describeIntegrals(work->total);
    data["scope"] = "committedOwnerIntegrals";
    data["absolutePressureWorkJoules"] = work->absolutePressureWorkJoules;
    data["absoluteGravityWorkJoules"] = work->absoluteGravityWorkJoules;
    return data;
}

json describeBalance(const simulation::motion::MotionBalance& balance) {
    if (!std::isfinite(balance.internalEnergyChangeJoules) || !std::isfinite(balance.kineticEnergyChangeJoules) ||
        !std::isfinite(balance.potentialEnergyChangeJoules) || !std::isfinite(balance.energyResidualJoules) ||
        !std::isfinite(balance.energyExchangeJoules) || !std::isfinite(balance.energyAllowanceJoules) ||
        !world::finitePosition(balance.momentumResidualKilogramMetersPerSecond) ||
        !world::finitePosition(balance.angularMomentumResidualKilogramSquareMetersPerSecond) ||
        !world::finitePosition(balance.centerOfMassResidualMeters)) {
        return unavailableDiagnostic("nonfiniteMotionBalance");
    }
    return {{"availability", "available"},
            {"scope", "committedMotionBalance"},
            {"internalEnergyChangeJoules", balance.internalEnergyChangeJoules},
            {"kineticEnergyChangeJoules", balance.kineticEnergyChangeJoules},
            {"potentialEnergyChangeJoules", balance.potentialEnergyChangeJoules},
            {"energyResidualJoules", balance.energyResidualJoules},
            {"energyExchangeJoules", balance.energyExchangeJoules},
            {"energyAllowanceJoules", balance.energyAllowanceJoules},
            {"momentumResidualKilogramMetersPerSecond", coordinates(balance.momentumResidualKilogramMetersPerSecond)},
            {"angularMomentumResidualKilogramSquareMetersPerSecond",
             coordinates(balance.angularMomentumResidualKilogramSquareMetersPerSecond)},
            {"centerOfMassResidualMeters", coordinates(balance.centerOfMassResidualMeters)}};
}
} // namespace

nlohmann::json describeInstantMotion(const Snapshot& snapshot) {
    const auto motion = engine::planetDiagnostics::readPlanetMotion(snapshot);
    if (!motion) {
        return unavailableDiagnostic(motion.error());
    }
    const auto& fields = *snapshot.sample->matter->fields;
    return {{"availability", "available"},
            {"scope", "maximumMagnitudeAcrossMaterialOwners"},
            {"meanVelocityMetersPerSecond", describeMaximum(motion->meanVelocityMetersPerSecond, fields)},
            {"cornerVelocityMetersPerSecond", describeMaximum(motion->cornerVelocityMetersPerSecond, fields)},
            {"pressureAccelerationMetersPerSecondSquared",
             describeMaximum(motion->pressureAccelerationMetersPerSecondSquared, fields)},
            {"gravityAccelerationMetersPerSecondSquared",
             describeMaximum(motion->gravityAccelerationMetersPerSecondSquared, fields)},
            {"resultantAccelerationMetersPerSecondSquared",
             describeMaximum(motion->resultantAccelerationMetersPerSecondSquared, fields)}};
}

nlohmann::json describeIntervalMotion(const Snapshot& snapshot) {
    if (!snapshot.lastInterval || snapshot.lastInterval->after != engine::planetRun::describeRevision(snapshot) ||
        !snapshot.motion || snapshot.motion->substeps == 0) {
        return unavailableDiagnostic("noConfirmedMotion");
    }
    const auto& report = *snapshot.motion;
    const auto& interval = *snapshot.lastInterval;
    const auto duration = interval.after.time.elapsedSeconds - interval.before.time.elapsedSeconds;
    if (duration <= 0 || !std::isfinite(report.elapsedSeconds) || !(report.elapsedSeconds > 0) ||
        !std::isfinite(report.longestSubstepSeconds) || !(report.shortestSubstepSeconds > 0) ||
        report.longestSubstepSeconds < report.shortestSubstepSeconds || !std::isfinite(report.maximumRelativeError)) {
        return unavailableDiagnostic("invalidMotionCoverage");
    }
    const auto& shift = interval.centerOfMassDisplacementMeters;
    return {{"availability", "available"},
            {"scope", "committedRootMotion"},
            {"durationSeconds", duration.str()},
            {"coveredSeconds", report.elapsedSeconds},
            {"substeps", std::to_string(report.substeps)},
            {"rejectedSubsteps", std::to_string(report.rejectedSubsteps)},
            {"shortestSubstepSeconds", report.shortestSubstepSeconds},
            {"longestSubstepSeconds", report.longestSubstepSeconds},
            {"maximumRelativeError", report.maximumRelativeError},
            {"centerOfMassDisplacementMeters", shift ? coordinates(*shift) : json(nullptr)},
            {"maximumCornerDisplacement", describeDisplacement(interval)},
            {"work", describeWork(snapshot)},
            {"balance", describeBalance(report.balance)}};
}

nlohmann::json describeOwnerWork(const Snapshot& snapshot, std::size_t point) {
    const auto& interval = snapshot.lastInterval;
    if (!interval || interval->after != engine::planetRun::describeRevision(snapshot) || !snapshot.motion ||
        snapshot.motion->substeps == 0) {
        return unavailableDiagnostic("noConfirmedMotion");
    }
    const auto& work = snapshot.motion->work;
    if (work.size() != snapshot.sample->matter->fields->extents.size() || point >= work.size()) {
        return unavailableDiagnostic("incompleteOwnerWork");
    }
    auto data = describeIntegrals(work[point]);
    data["scope"] = "committedMaterialOwner";
    data["point"] = point;
    data["start"] = describeBoundary(interval->before);
    data["end"] = describeBoundary(interval->after);
    return data;
}
} // namespace derivean::application
