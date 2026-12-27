#pragma once

#include "live-surface-time/constant/LiveSurfaceTimeConstants.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <cmath>

namespace derivean::engine::liveSurfaceTime {

// Determines whether a snapshot update crosses a geological epoch boundary (requiring full retirement of sub-meter
// Day-Time surface scars and persistent surface-flow tiles) versus a continuous Day-Time step on the same planet.
[[nodiscard]] inline bool isGeologicalEpochJump(bool sameRunIdentity, bool hasPriorTimestamp,
                                                const ExactLiveSurfaceTimestamp& previousTimestamp,
                                                const ExactLiveSurfaceTimestamp& nextTimestamp,
                                                simulation::time::TimeMode nextTimeMode,
                                                bool matterRevisionChanged) noexcept {
    if (!sameRunIdentity) {
        return true;
    }
    if (!hasPriorTimestamp) {
        return false;
    }
    const double deltaSeconds = liveSurfaceTimestampDifferenceSeconds(nextTimestamp, previousTimestamp);
    if (!std::isfinite(deltaSeconds) || deltaSeconds < -1.0e-3 ||
        deltaSeconds >= geologicalEpochResetThresholdSeconds) {
        return true;
    }
    if (matterRevisionChanged && nextTimeMode == simulation::time::TimeMode::DeepTime && deltaSeconds > 0.0) {
        return true;
    }
    return false;
}

// Computes the non-regressing snapshot-relative localElapsedSeconds offset when re-entering 3D surface mode so a small
// Day-Time advance after local exploration never moves the effective surface clock backwards and wipes Day-Time scars.
[[nodiscard]] inline double resolveReentryLocalElapsedSeconds(
    bool sameRunIdentity, bool hasPriorEpochSnapshot, const ExactLiveSurfaceTimestamp& priorEpochSnapshotTimestamp,
    bool hasPriorEffectiveTimestamp, const ExactLiveSurfaceTimestamp& priorEffectiveTimestamp,
    double priorLocalElapsedSeconds, const ExactLiveSurfaceTimestamp& nextSnapshotTimestamp,
    simulation::time::TimeMode nextTimeMode, bool matterRevisionChanged) noexcept {
    if (!sameRunIdentity) {
        return 0.0;
    }
    if (hasPriorEpochSnapshot && isGeologicalEpochJump(true, true, priorEpochSnapshotTimestamp, nextSnapshotTimestamp,
                                                       nextTimeMode, matterRevisionChanged)) {
        return 0.0;
    }
    if (!matterRevisionChanged) {
        return (std::isfinite(priorLocalElapsedSeconds) && priorLocalElapsedSeconds > 0.0) ? priorLocalElapsedSeconds
                                                                                           : 0.0;
    }
    if (nextTimeMode != simulation::time::TimeMode::DayTime || !hasPriorEffectiveTimestamp) {
        return 0.0;
    }
    const double remainingOffsetSeconds =
        liveSurfaceTimestampDifferenceSeconds(priorEffectiveTimestamp, nextSnapshotTimestamp);
    if (!std::isfinite(remainingOffsetSeconds) || remainingOffsetSeconds <= 0.0) {
        return 0.0;
    }
    return remainingOffsetSeconds;
}

} // namespace derivean::engine::liveSurfaceTime
