#include "Replay.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "planet-diagnostics-replay/CheckDiagnosticInventory.hpp"
#include "planet-diagnostics-replay/CheckMotionReadings.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include <sstream>

namespace derivean::engine::test::motionReplay {
void observeReport(planetRestart::FieldEvidence& evidence, const simulation::motion::MotionReport& report) {
    const auto& balance = report.balance;
    evidence.field("motion.substeps", "count", report.substeps);
    evidence.field("motion.rejectedSubsteps", "count", report.rejectedSubsteps);
    evidence.field("motion.elapsed", "s", report.elapsedSeconds);
    evidence.field("motion.shortest", "s", report.shortestSubstepSeconds);
    evidence.field("motion.longest", "s", report.longestSubstepSeconds);
    evidence.field("motion.maximumRelativeError", "fraction", report.maximumRelativeError);
    evidence.field("motion.internalEnergyChange", "J", balance.internalEnergyChangeJoules);
    evidence.field("motion.kineticEnergyChange", "J", balance.kineticEnergyChangeJoules);
    evidence.field("motion.potentialEnergyChange", "J", balance.potentialEnergyChangeJoules);
    evidence.field("motion.energyResidual", "J", balance.energyResidualJoules);
    evidence.field("motion.energyExchange", "J", balance.energyExchangeJoules);
    evidence.field("motion.energyAllowance", "J", balance.energyAllowanceJoules);
    evidence.vector("motion.momentumResidual", "kg m/s", balance.momentumResidualKilogramMetersPerSecond);
    evidence.vector("motion.angularMomentumResidual", "kg m²/s",
                    balance.angularMomentumResidualKilogramSquareMetersPerSecond);
    evidence.vector("motion.centerOfMassResidual", "m", balance.centerOfMassResidualMeters);
    evidence.field("motion.work.size", "owners", report.work.size());
    for (const auto& work : report.work) {
        evidence.field("motion.pressureWork", "J", work.pressureWorkJoules);
        evidence.field("motion.gravityWork", "J", work.gravityWorkJoules);
        evidence.vector("motion.pressureImpulse", "kg m/s", work.pressureImpulseKilogramMetersPerSecond);
        evidence.vector("motion.gravityImpulse", "kg m/s", work.gravityImpulseKilogramMetersPerSecond);
        evidence.vector("motion.gravityLoadImpulse", "kg m/s", work.gravityLoadImpulseKilogramMetersPerSecond);
        ++evidence.region;
    }
    evidence.region = 0;
}

void compareReports(const simulation::motion::MotionReport& expected, const simulation::motion::MotionReport& actual,
                    std::string_view label) {
    std::stringstream storage{std::ios::in | std::ios::out | std::ios::binary};
    const auto observe = [&](const auto& receipt, bool record) {
        planetRestart::FieldEvidence evidence{storage, std::string(label), record};
        observeReport(evidence, receipt);
        evidence.finish();
    };
    observe(expected, true);
    observe(actual, false);
}

void checkInstant(const Snapshot& snapshot) {
    require(!snapshot.lastInterval && snapshot.hasBoundMotion() && snapshot.motion->substeps == 0 &&
                snapshot.motion->rejectedSubsteps == 0 && snapshot.motion->elapsedSeconds == 0 &&
                snapshot.motion->shortestSubstepSeconds == 0 && snapshot.motion->longestSubstepSeconds == 0 &&
                snapshot.motion->maximumRelativeError == 0 && snapshot.motion->work.empty() &&
                snapshot.motion->acceleration.size() == snapshot.material.size(),
            "a newly initialized, restored or clock-only boundary lost its acceleration or retained work");
    planetDiagnosticsReplay::checkAcceleration(snapshot);
}

void checkInterval(const Snapshot& before, const Snapshot& after, const world::MaterialFields* motionStart) {
    const auto opening = planetRun::describeRevision(before);
    const auto closing = planetRun::describeRevision(after);
    const auto label = std::format("step {} revision {} | ", closing.time.step, closing.revision);
    require(after.hasBoundMotion() && after.lastInterval && opening.runIdentity == closing.runIdentity &&
                opening.revision + 1 == closing.revision && after.lastInterval->before == opening &&
                after.lastInterval->after == closing,
            label + "missing the accepted motion or the exact enclosing interval");
    const auto& receipt = *after.lastInterval;
    const auto& counts = receipt.counts;
    const auto& report = *after.motion;
    require(receipt.endpointBalance && counts.acceptedIntervals > 0 &&
                receipt.materialVolumesBefore == before.material.size() &&
                receipt.materialVolumesAfter == after.material.size() &&
                (counts.spatialRepairs > 0) == (counts.refinedParents > 0) &&
                (counts.refinedParents > 0) == (after.material.size() > before.material.size()),
            label + "incorrect remap counts, allowance, endpoint data or material sizes");
    compare(receipt.gravitationalPotentialEnergyChangeJoules, report.balance.potentialEnergyChangeJoules,
            label + "remap contribution to S05 J", receipt.gravitationalRemapAllowanceJoules.value_or(0));
    const ExactSeconds elapsed = closing.time.elapsedSeconds - opening.time.elapsedSeconds;
    // Every requested duration in this replay is an exact dyadic number of seconds.
    require(std::isfinite(report.elapsedSeconds) &&
                ExactSeconds{world::rationalCoordinate(report.elapsedSeconds)} == elapsed,
            std::format("{}motion covered {} s, expected {} s", label, report.elapsedSeconds, elapsed.str()));
    require(elapsed > 0 && report.substeps == counts.acceptedIntervals && report.shortestSubstepSeconds > 0 &&
                report.shortestSubstepSeconds <= report.longestSubstepSeconds &&
                report.longestSubstepSeconds <= report.elapsedSeconds &&
                report.acceleration.size() == after.material.size() && report.work.size() == after.material.size(),
            label + "missing substeps, material work or acceleration");
    planetDiagnosticsReplay::checkAcceleration(after);
    const auto& original = *before.sample->matter->fields;
    const auto& start = motionStart ? *motionStart : original;
    require(start.revision == original.revision && start.extents.size() == after.material.size() &&
                start.components == after.sample->matter->fields->components &&
                start.componentOffsets == after.sample->matter->fields->componentOffsets &&
                (&start != &original) == (counts.refinedParents != 0),
            label + "missing the opening motion partition after spatial repair");
    const auto velocity = planetDiagnosticsReplay::checkEndpointBalance(before, after, start);
    checkReportedBalance(before, after, velocity, label);
    const auto& fields = *after.sample->matter->fields;
    require(std::ranges::any_of(fields.momentumKilogramMetersPerSecond,
                                [](auto value) {
                                    return value != world::Vector3Double{};
                                }) &&
                fields.momentumKilogramMetersPerSecond != start.momentumKilogramMetersPerSecond &&
                !std::ranges::equal(fields.extents, start.extents,
                                    [](const auto& first, const auto& second) {
                                        return first.cornersMeters == second.cornersMeters;
                                    }),
            label + "the moving replay failed to exercise both momentum and geometry");
}

void compareBoundary(const Snapshot& expected, const Snapshot& actual, std::string_view label, BoundaryScope scope) {
    if (scope != BoundaryScope::fieldsOnly) {
        const bool required = scope == BoundaryScope::interval;
        require(expected.lastInterval.has_value() == required && actual.lastInterval.has_value() == required,
                std::format("{} | interval presence must be {} on both boundaries", label, required));
        if (!required) {
            checkInstant(expected);
            checkInstant(actual);
        }
    }
    std::stringstream storage{std::ios::in | std::ios::out | std::ios::binary};
    const auto visit = [&](const Snapshot& snapshot, bool record) {
        planetRestart::FieldEvidence evidence{storage, std::string(label), record};
        planetRestart::observePlanet(evidence, snapshot);
        if (scope == BoundaryScope::interval) {
            observeReport(evidence, *snapshot.motion);
        }
        evidence.finish();
    };
    visit(expected, true);
    visit(actual, false);
}

void checkReceiptComparison(const Snapshot& initial) {
    auto extra = initial;
    extra.lastInterval.emplace();
    const auto reject = [](const Snapshot& expected, const Snapshot& actual, BoundaryScope scope) {
        try {
            compareBoundary(expected, actual, "mismatched receipt", scope);
        } catch (const std::runtime_error& failure) {
            require(std::string_view(failure.what()).contains("interval presence"), failure.what());
            return;
        }
        throw std::runtime_error("accepted incompatible interval receipts");
    };
    compareBoundary(initial, initial, "matching initial snapshots", BoundaryScope::instant);
    for (const auto scope : {BoundaryScope::instant, BoundaryScope::interval}) {
        reject(initial, extra, scope);
        reject(extra, initial, scope);
    }
    reject(initial, initial, BoundaryScope::interval);
    reject(extra, extra, BoundaryScope::instant);
}
} // namespace derivean::engine::test::motionReplay
