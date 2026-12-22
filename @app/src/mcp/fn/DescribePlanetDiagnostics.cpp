#include "mcp/fn/DescribePlanetDiagnostics.hpp"

#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribePlanetDiagnosticsInventory.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <nlohmann/json.hpp>
#include <string>
#include <string_view>

namespace derivean::application {

nlohmann::json unavailableDiagnostic(std::string_view reason) {
    return {{"availability", "unavailable"}, {"reason", reason}};
}

namespace {

using engine::planetInterval::CommittedInterval;
using engine::planetInterval::EndpointBalance;
using engine::planetRun::Revision;
using nlohmann::json;

json gap(std::string_view reason) {
    return {{"status", "gap"}, {"reason", reason}};
}

PlanetDiagnosticsCursor cursorFor(const Revision& boundary) {
    return {boundary.runIdentity, boundary.revision, boundary.time.mode};
}

json describeCursor(const PlanetDiagnosticsCursor& cursor) {
    return {{"runIdentity", std::to_string(cursor.runIdentity)},
            {"revision", std::to_string(cursor.revision)},
            {"timeMode", timeModeName(cursor.timeMode)}};
}

json describeContinuity(std::optional<PlanetDiagnosticsCursor> previous, const PlanetDiagnosticsCursor& current,
                        const CommittedInterval* interval) {
    if (!previous) {
        return {{"status", "untracked"}};
    }
    if (previous->runIdentity != current.runIdentity) {
        return gap("runChanged");
    }
    if (previous->timeMode != current.timeMode) {
        return gap("timeModeChanged");
    }
    if (*previous == current) {
        return {{"status", "unchanged"}};
    }
    if (previous->revision > current.revision) {
        return gap("cursorAhead");
    }
    if (!interval) {
        return gap("noConfirmedInterval");
    }
    if (*previous == cursorFor(interval->before)) {
        return {{"status", "adjacent"}};
    }
    return gap("revisionsSkipped");
}

std::string_view missingIntervalReason(const engine::planetRun::Status& status, const Revision& boundary) {
    if (status.origin && status.origin->revision == boundary.revision && status.origin->time == boundary.time) {
        return "restoredBoundary";
    }
    if (boundary.time.step == 0 && boundary.time.mode == simulation::time::TimeMode::DeepTime &&
        boundary.time.elapsedSeconds == simulation::time::ExactSeconds{0}) {
        return "initialBoundary";
    }
    if (boundary.time.mode == simulation::time::TimeMode::DayTime) {
        return "dayTimeBoundary";
    }
    return "noConfirmedInterval";
}

json describeEndpointBalance(const EndpointBalance& balance) {
    return {{"availability", "available"},
            {"scope",
             balance.spatiallyVarying ? "wholePlanetMaterialEndpoints" : "wholePlanetHomogeneousMaterialEndpoints"},
            {"quantityKind", "endMinusStart"},
            {"componentMassChanges", describeDiagnosticComponentMasses(balance.components)},
            {"internalEnergyJoules", balance.internalEnergyJoules},
            {"resolvedKineticEnergyJoules", balance.resolvedKineticEnergyJoules},
            {"linearMomentumKilogramMetersPerSecond", coordinates(balance.linearMomentumKilogramMetersPerSecond)},
            {"angularMomentumOriginMeters", {0, 0, 0}},
            {"angularMomentumKilogramMetersSquaredPerSecond",
             coordinates(balance.angularMomentumKilogramMetersSquaredPerSecond)},
            {"externalLinearMomentumKilogramMetersPerSecond",
             coordinates(balance.externalLinearMomentumKilogramMetersPerSecond)},
            {"externalAngularMomentumKilogramMetersSquaredPerSecond",
             coordinates(balance.externalAngularMomentumKilogramMetersSquaredPerSecond)}};
}

json describePotentialChange(const CommittedInterval& interval) {
    const auto& allowance = interval.gravitationalRemapAllowanceJoules;
    return {{"availability", "available"},
            {"scope", "wholePlanetS05SourceEndpoints"},
            {"quantityKind", "endMinusStart"},
            {"valueKind", "numericalEstimateDifference"},
            {"joules", interval.gravitationalPotentialEnergyChangeJoules},
            {"remapAllowanceJoules", allowance ? json(*allowance) : json(nullptr)}};
}

json describeInterval(const CommittedInterval& interval) {
    return {{"availability", "available"},
            {"start", describeBoundary(interval.before)},
            {"end", describeBoundary(interval.after)},
            {"materialVolumesBefore", std::to_string(interval.materialVolumesBefore)},
            {"materialVolumesAfter", std::to_string(interval.materialVolumesAfter)},
            {"endpointBalance", interval.endpointBalance ? describeEndpointBalance(*interval.endpointBalance)
                                                         : unavailableDiagnostic("materialEndpointReductionFailed")},
            {"contactTransfers", unavailableDiagnostic("evidenceNotRetained")},
            {"externalWork", unavailableDiagnostic("mechanismInactive")},
            {"gravitationalPotentialEnergyChange", describePotentialChange(interval)},
            {"subintervalBalances", unavailableDiagnostic("evidenceNotRetained")},
            {"spatialPrecision", unavailableDiagnostic("errorEstimateNotRetained")}};
}

json describeConfiguration(const engine::planetRun::Status& status) {
    const auto& configuration = status.configuration;
    return {{"seed", std::to_string(configuration.seed)},
            {"surfaceRefinements", configuration.surfaceRefinements},
            {"stepCount", std::to_string(configuration.stepCount)},
            {"mixingAmplitude", configuration.mixingAmplitude},
            {"initializationVersion", status.snapshot->version},
            {"simulationVersion", engine::planetRun::planetSimulationVersion},
            {"initialPointCount", std::to_string(status.snapshot->initialPointCount)}};
}

} // namespace

nlohmann::json describePlanetDiagnostics(const engine::planetRun::Status& status,
                                         std::optional<PlanetDiagnosticsCursor> previous) {
    if (!status.snapshot) {
        return {{"worldAvailable", false},
                {"continuity", gap("noWorld")},
                {"lastInterval", unavailableDiagnostic("noWorld")}};
    }
    const auto& snapshot = *status.snapshot;
    const auto boundary = engine::planetRun::describeRevision(snapshot);
    const auto current = cursorFor(boundary);
    // Only the interval whose exact successor is this sample can accompany the instantaneous inventory.
    const auto* interval =
        snapshot.lastInterval && snapshot.lastInterval->after == boundary ? &*snapshot.lastInterval : nullptr;
    return {{"worldAvailable", true},
            {"cursor", describeCursor(current)},
            {"configuration", describeConfiguration(status)},
            {"instant",
             {{"step", std::to_string(boundary.time.step)},
              {"elapsedSeconds", boundary.time.elapsedSeconds.str()},
              {"atmosphere", describePlanetDiagnosticAtmosphere(snapshot)},
              {"inventory", describePlanetDiagnosticInventory(snapshot)}}},
            {"continuity", describeContinuity(previous, current, interval)},
            {"lastInterval",
             interval ? describeInterval(*interval) : unavailableDiagnostic(missingIntervalReason(status, boundary))}};
}

} // namespace derivean::application
