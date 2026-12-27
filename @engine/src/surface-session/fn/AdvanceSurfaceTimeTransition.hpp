#pragma once

#include "planet-run/schema/RunStatus.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-session/schema/SurfaceTimeTransitionState.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <expected>
#include <string>
#include <utility>

namespace derivean::engine::surfaceSession {

inline constexpr auto surfaceTimeTransitionPauseTimeout = std::chrono::milliseconds(3000);
inline constexpr auto surfaceTimeTransitionModeTimeout = std::chrono::milliseconds(3000);
inline constexpr auto surfaceTimeTransitionAdvanceTimeout = std::chrono::milliseconds(12000);

namespace detail {

inline SurfaceTimeTransitionStepResult failSurfaceTimeTransition(SurfaceTimeTransitionRequest& request,
                                                                 std::string message) {
    request.stage = SurfaceTimeTransitionStage::Failed;
    request.errorMessage = message;
    return SurfaceTimeTransitionStepResult{
        .stateChanged = true,
        .readyToFinalize = false,
        .failed = true,
        .errorMessage = std::move(message),
    };
}

template <class Controller, class SnapshotType>
inline SurfaceTimeTransitionStepResult dispatchDayTimeAdvanceStage(SurfaceTimeTransitionRequest& request,
                                                                   Controller& runController,
                                                                   const SnapshotType& snapshot, bool surfaceActive,
                                                                   double currentLocalElapsedSeconds,
                                                                   std::chrono::steady_clock::time_point nowClock) {
    if (request.kind == SurfaceTimeTransitionKind::DayTimeJump) {
        const double safeLocalElapsedSeconds =
            (std::isfinite(currentLocalElapsedSeconds) && currentLocalElapsedSeconds > 0.0) ? currentLocalElapsedSeconds
                                                                                            : 0.0;
        if (safeLocalElapsedSeconds > 1.0e15) {
            return failSurfaceTimeTransition(request, "Local elapsed surface time exceeds safe Day Time jump range.");
        }
        const auto carriedWholeSeconds = static_cast<std::int64_t>(std::floor(safeLocalElapsedSeconds));
        request.targetSubSecondRemainder =
            std::clamp(safeLocalElapsedSeconds - static_cast<double>(carriedWholeSeconds), 0.0, 0.999999);
        const std::int64_t totalWholeAdvanceSeconds = carriedWholeSeconds + request.requestedJumpSeconds;
        request.previousRevision = snapshot.revision();
        if (auto jumped = runController.advanceDayTime(simulation::time::ExactSeconds{totalWholeAdvanceSeconds});
            !jumped) {
            return failSurfaceTimeTransition(request, std::move(jumped.error()));
        }
        request.stage = SurfaceTimeTransitionStage::WaitingForDayTimeAdvance;
        request.stageDeadline = nowClock + surfaceTimeTransitionAdvanceTimeout;
        return SurfaceTimeTransitionStepResult{.stateChanged = true};
    }

    if (!request.bolideForecast.has_value()) {
        return failSurfaceTimeTransition(request, "Missing bolide forecast for surface watch transition.");
    }
    const auto& forecast = *request.bolideForecast;
    const auto snapshotTimestamp =
        surfaceBolides::makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds);
    const double safeLocalSeconds =
        (surfaceActive && std::isfinite(currentLocalElapsedSeconds) && currentLocalElapsedSeconds > 0.0)
            ? currentLocalElapsedSeconds
            : 0.0;
    const auto currentEffectiveTimestamp =
        surfaceActive ? surfaceBolides::advanceBolideTimestamp(snapshotTimestamp, safeLocalSeconds) : snapshotTimestamp;
    const double leadTimeSeconds =
        surfaceBolides::bolideTimestampDifferenceSeconds(forecast.impactTimestamp, currentEffectiveTimestamp);
    if (leadTimeSeconds <= 0.25) {
        return failSurfaceTimeTransition(request, "This bolide has already impacted.");
    }
    request.targetSubSecondRemainder = surfaceActive ? safeLocalSeconds : 0.0;
    if (leadTimeSeconds > surfaceBolides::localBolideWatchLeadTimeSeconds) {
        const auto targetTimestamp = surfaceBolides::advanceBolideTimestamp(
            forecast.impactTimestamp, -surfaceBolides::localBolideWatchLeadTimeSeconds);
        const double jumpFromSnapshotSeconds =
            surfaceBolides::bolideTimestampDifferenceSeconds(targetTimestamp, snapshotTimestamp);
        const auto wholeJumpSeconds = static_cast<std::int64_t>(std::floor(jumpFromSnapshotSeconds));
        request.targetSubSecondRemainder =
            std::clamp(jumpFromSnapshotSeconds - static_cast<double>(wholeJumpSeconds), 0.0, 0.999999);
        if (wholeJumpSeconds >= 1) {
            request.previousRevision = snapshot.revision();
            if (auto jumped = runController.advanceDayTime(simulation::time::ExactSeconds{wholeJumpSeconds}); !jumped) {
                return failSurfaceTimeTransition(request, std::move(jumped.error()));
            }
            request.stage = SurfaceTimeTransitionStage::WaitingForDayTimeAdvance;
            request.stageDeadline = nowClock + surfaceTimeTransitionAdvanceTimeout;
            return SurfaceTimeTransitionStepResult{.stateChanged = true};
        }
    }
    request.stage = SurfaceTimeTransitionStage::ReadyToFinalize;
    return SurfaceTimeTransitionStepResult{.stateChanged = true, .readyToFinalize = true};
}

} // namespace detail

// Advances an active non-blocking surface time transition state machine by one poll without ever sleeping.
template <class Controller, class SynchronizeBeforeJump, class ReadLocalElapsedSeconds>
[[nodiscard]] SurfaceTimeTransitionStepResult advanceSurfaceTimeTransition(
    SurfaceTimeTransitionRequest& request, Controller& runController, bool surfaceActive,
    SynchronizeBeforeJump&& synchronizeBeforeJump, ReadLocalElapsedSeconds&& readLocalElapsedSeconds,
    std::chrono::steady_clock::time_point nowClock = std::chrono::steady_clock::now()) {
    if (!request.isActive()) {
        return {};
    }
    if (request.stage == SurfaceTimeTransitionStage::ReadyToFinalize) {
        return SurfaceTimeTransitionStepResult{.readyToFinalize = true};
    }

    const auto status = runController.read();
    if (status.runIdentity != request.initialRunIdentity) {
        return detail::failSurfaceTimeTransition(request, "Planet run changed during surface time transition.");
    }
    if (status.phase == planetRun::Phase::failed) {
        return detail::failSurfaceTimeTransition(
            request, status.error.empty() ? "Planet calculation failed during surface time transition." : status.error);
    }

    if (request.stage == SurfaceTimeTransitionStage::WaitingForPause) {
        if (planetRun::isActivePlanetRunPhase(status.phase) || status.phase == planetRun::Phase::initializing) {
            if (nowClock >= request.stageDeadline) {
                return detail::failSurfaceTimeTransition(
                    request, request.kind == SurfaceTimeTransitionKind::DayTimeJump
                                 ? "Could not pause planet calculation before Day Time jump."
                                 : "Could not pause planet calculation before watching impact.");
            }
            return {};
        }
        if (status.phase != planetRun::Phase::paused || !status.snapshot || status.snapshot->columns() == nullptr) {
            return detail::failSurfaceTimeTransition(request,
                                                     "No paused planet available for surface time transition.");
        }
        if (request.kind == SurfaceTimeTransitionKind::DayTimeJump) {
            synchronizeBeforeJump(*status.snapshot);
        }
        if (status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
            if (auto entered = runController.enterDayTime(); !entered) {
                return detail::failSurfaceTimeTransition(request, std::move(entered.error()));
            }
            request.stage = SurfaceTimeTransitionStage::WaitingForDayTimeMode;
            request.stageDeadline = nowClock + surfaceTimeTransitionModeTimeout;
            return SurfaceTimeTransitionStepResult{.stateChanged = true};
        }
        return detail::dispatchDayTimeAdvanceStage(request, runController, *status.snapshot, surfaceActive,
                                                   readLocalElapsedSeconds(), nowClock);
    }

    if (request.stage == SurfaceTimeTransitionStage::WaitingForDayTimeMode) {
        if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->columns() != nullptr &&
            status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime) {
            return detail::dispatchDayTimeAdvanceStage(request, runController, *status.snapshot, surfaceActive,
                                                       readLocalElapsedSeconds(), nowClock);
        }
        if (nowClock >= request.stageDeadline) {
            return detail::failSurfaceTimeTransition(request, request.kind == SurfaceTimeTransitionKind::DayTimeJump
                                                                  ? "Timed out entering Day Time."
                                                                  : "Timed out entering Day Time for bolide watch.");
        }
        return {};
    }

    if (request.stage == SurfaceTimeTransitionStage::WaitingForDayTimeAdvance) {
        if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->columns() != nullptr &&
            status.snapshot->revision() != request.previousRevision) {
            request.stage = SurfaceTimeTransitionStage::ReadyToFinalize;
            return SurfaceTimeTransitionStepResult{.stateChanged = true, .readyToFinalize = true};
        }
        if (nowClock >= request.stageDeadline) {
            return detail::failSurfaceTimeTransition(request, request.kind == SurfaceTimeTransitionKind::DayTimeJump
                                                                  ? "Timed out advancing Day Time."
                                                                  : "Timed out advancing Day Time to T-30s.");
        }
        return {};
    }

    return {};
}

} // namespace derivean::engine::surfaceSession
