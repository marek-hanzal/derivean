#pragma once

#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <optional>

namespace derivean::engine::surfaceSession {

// Resolves the snapshot-relative surface.localElapsedSeconds offset when entering, re-entering, or finalizing a
// Day-Time / WatchUpcomingBolide transition for nextSnapshot. Combines revision changes across all live subsystems
// with logical OR, ignores an already-rekeyed flow store so it never fabricates a future timestamp, and guarantees
// that the effective surface clock never overshoots or regresses behind any prior Day-Time hazard timestamp.
[[nodiscard]] inline double resolveSurfaceLocalElapsedSecondsForSnapshot(
    const planetRun::Snapshot& nextSnapshot, const surfaceFlowPatch::PersistentSurfaceFlowStore* flowStore,
    const surfaceBolides::LiveSurfaceBolideSystem* bolideSystem,
    const seismicMechanics::LiveSeismicSystem* seismicSystem, double currentLocalElapsedSeconds,
    std::optional<double> requestedSubSecondRemainder = std::nullopt) noexcept {
    if (!nextSnapshot.sample) {
        return 0.0;
    }
    const std::uint64_t nextRunIdentity = nextSnapshot.runIdentity;
    const std::uint64_t nextMatterRevision = nextSnapshot.revision();
    const auto nextSnapshotTimestamp =
        liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(nextSnapshot.sample->time.elapsedSeconds);
    const simulation::time::TimeMode nextTimeMode = nextSnapshot.sample->time.mode;
    const double safeCurrentElapsed = (std::isfinite(currentLocalElapsedSeconds) && currentLocalElapsedSeconds > 0.0)
                                          ? currentLocalElapsedSeconds
                                          : 0.0;
    const double safeRequestedRemainder = (requestedSubSecondRemainder && std::isfinite(*requestedSubSecondRemainder) &&
                                           *requestedSubSecondRemainder > 0.0)
                                              ? *requestedSubSecondRemainder
                                              : 0.0;

    bool sameRunSession = false;
    bool anySubsystemRevisionChanged = false;
    bool hasPriorEpochSnapshot = false;
    liveSurfaceTime::ExactLiveSurfaceTimestamp priorEpochSnapshotTimestamp{};
    bool hasPriorEffectiveTimestamp = false;
    liveSurfaceTime::ExactLiveSurfaceTimestamp priorEffectiveTimestamp{};
    const auto trackPriorEffective = [&](const liveSurfaceTime::ExactLiveSurfaceTimestamp& candidate) noexcept {
        if (!hasPriorEffectiveTimestamp ||
            liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(candidate, priorEffectiveTimestamp) > 0.0) {
            priorEffectiveTimestamp = candidate;
            hasPriorEffectiveTimestamp = true;
        }
    };

    if (flowStore != nullptr && flowStore->sourceRunIdentity == nextRunIdentity) {
        sameRunSession = true;
        const bool storeRevisionChanged = flowStore->sourceMatterRevision != nextMatterRevision;
        anySubsystemRevisionChanged = anySubsystemRevisionChanged || storeRevisionChanged;
        if (flowStore->hasEpochClock) {
            hasPriorEpochSnapshot = true;
            priorEpochSnapshotTimestamp = flowStore->lastEpochTimestamp;
            const bool storeAlreadyAtNextSnapshot =
                !storeRevisionChanged && std::abs(liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(
                                             flowStore->lastEpochTimestamp, nextSnapshotTimestamp)) <= 1.0e-6;
            if (!storeAlreadyAtNextSnapshot) {
                trackPriorEffective(
                    liveSurfaceTime::advanceLiveSurfaceTimestamp(flowStore->lastEpochTimestamp, safeCurrentElapsed));
            }
        }
    }
    if (bolideSystem != nullptr && bolideSystem->initialized && bolideSystem->sourceRunIdentity == nextRunIdentity) {
        sameRunSession = true;
        anySubsystemRevisionChanged =
            anySubsystemRevisionChanged || (bolideSystem->sourceMatterRevision != nextMatterRevision);
        trackPriorEffective(bolideSystem->currentTimestamp);
    }
    if (seismicSystem != nullptr && seismicSystem->initialized && seismicSystem->sourceRunIdentity == nextRunIdentity) {
        sameRunSession = true;
        anySubsystemRevisionChanged =
            anySubsystemRevisionChanged || (seismicSystem->sourceMatterRevision != nextMatterRevision);
        trackPriorEffective(seismicSystem->currentTimestamp);
    }

    if (requestedSubSecondRemainder.has_value()) {
        if (!sameRunSession ||
            (hasPriorEpochSnapshot &&
             liveSurfaceTime::isGeologicalEpochJump(true, true, priorEpochSnapshotTimestamp, nextSnapshotTimestamp,
                                                    nextTimeMode, anySubsystemRevisionChanged))) {
            return safeRequestedRemainder;
        }
        double nonRegressingFloor = 0.0;
        if (hasPriorEffectiveTimestamp) {
            const double remainingOffset =
                liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(priorEffectiveTimestamp, nextSnapshotTimestamp);
            if (std::isfinite(remainingOffset) && remainingOffset > 0.0) {
                nonRegressingFloor = remainingOffset;
            }
        }
        return std::max(safeRequestedRemainder, nonRegressingFloor);
    }

    return liveSurfaceTime::resolveReentryLocalElapsedSeconds(
        sameRunSession, hasPriorEpochSnapshot, priorEpochSnapshotTimestamp, hasPriorEffectiveTimestamp,
        priorEffectiveTimestamp, safeCurrentElapsed, nextSnapshotTimestamp, nextTimeMode, anySubsystemRevisionChanged);
}

} // namespace derivean::engine::surfaceSession
