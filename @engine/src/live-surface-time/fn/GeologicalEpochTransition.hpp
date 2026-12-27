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

} // namespace derivean::engine::liveSurfaceTime
