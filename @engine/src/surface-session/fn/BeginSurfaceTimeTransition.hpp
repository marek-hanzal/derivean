#pragma once

#include "surface-session/fn/AdvanceSurfaceTimeTransition.hpp"

#include <chrono>
#include <cstdint>
#include <expected>
#include <string>
#include <utility>

namespace derivean::engine::surfaceSession {

// Starts a non-blocking Day-Time jump transition (never sleeps the calling thread).
template <class Controller, class SynchronizeBeforeJump, class ReadLocalElapsedSeconds>
[[nodiscard]] std::expected<SurfaceTimeTransitionStepResult, std::string> beginDayTimeJumpTransition(
    SurfaceTimeTransitionRequest& request, Controller& runController, std::int64_t jumpSeconds,
    SynchronizeBeforeJump&& synchronizeBeforeJump, ReadLocalElapsedSeconds&& readLocalElapsedSeconds,
    std::chrono::steady_clock::time_point nowClock = std::chrono::steady_clock::now()) {
    if (request.isActive()) {
        return std::unexpected("Wait for the current Day Time jump to finish.");
    }
    const auto status = runController.read();
    if (status.phase == planetRun::Phase::initializing) {
        return std::unexpected("Wait for the planet to finish initializing.");
    }
    if (status.phase == planetRun::Phase::failed) {
        return std::unexpected(status.error.empty() ? "Planet calculation failed." : status.error);
    }
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }

    request = SurfaceTimeTransitionRequest{
        .kind = SurfaceTimeTransitionKind::DayTimeJump,
        .stage = SurfaceTimeTransitionStage::Idle,
        .initialRunIdentity = status.runIdentity,
        .previousRevision = status.snapshot->revision(),
        .requestedJumpSeconds = jumpSeconds,
    };

    if (planetRun::isActivePlanetRunPhase(status.phase)) {
        if (status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime) {
            request = {};
            return std::unexpected("Wait for the current Day Time jump to finish.");
        }
        if (status.phase == planetRun::Phase::running) {
            static_cast<void>(runController.pause());
        }
        request.stage = SurfaceTimeTransitionStage::WaitingForPause;
        request.stageDeadline = nowClock + surfaceTimeTransitionPauseTimeout;
        return SurfaceTimeTransitionStepResult{.stateChanged = true};
    }

    synchronizeBeforeJump(*status.snapshot);
    if (status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        if (auto entered = runController.enterDayTime(); !entered) {
            request = {};
            return std::unexpected(std::move(entered.error()));
        }
        request.stage = SurfaceTimeTransitionStage::WaitingForDayTimeMode;
        request.stageDeadline = nowClock + surfaceTimeTransitionModeTimeout;
        return SurfaceTimeTransitionStepResult{.stateChanged = true};
    }
    auto dispatched = detail::dispatchDayTimeAdvanceStage(request, runController, *status.snapshot, true,
                                                          readLocalElapsedSeconds(), nowClock);
    if (dispatched.failed) {
        std::string error = std::move(dispatched.errorMessage);
        request = {};
        return std::unexpected(std::move(error));
    }
    return dispatched;
}

// Starts a non-blocking upcoming-bolide watch transition (never sleeps the calling thread).
template <class Controller>
[[nodiscard]] std::expected<SurfaceTimeTransitionStepResult, std::string> beginWatchBolideTransition(
    SurfaceTimeTransitionRequest& request, Controller& runController,
    const surfaceBolides::UpcomingBolideForecast& forecast, bool surfaceActive, double currentLocalElapsedSeconds,
    std::chrono::steady_clock::time_point nowClock = std::chrono::steady_clock::now()) {
    if (request.isActive()) {
        return std::unexpected("Wait for the current surface time transition to finish.");
    }
    const auto status = runController.read();
    if (status.phase == planetRun::Phase::failed) {
        return std::unexpected(status.error.empty() ? "Planet calculation failed." : status.error);
    }
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }

    request = SurfaceTimeTransitionRequest{
        .kind = SurfaceTimeTransitionKind::WatchUpcomingBolide,
        .stage = SurfaceTimeTransitionStage::Idle,
        .initialRunIdentity = status.runIdentity,
        .previousRevision = status.snapshot->revision(),
        .bolideForecast = forecast,
    };

    if (planetRun::isActivePlanetRunPhase(status.phase) || status.phase == planetRun::Phase::initializing) {
        if (status.phase == planetRun::Phase::running) {
            static_cast<void>(runController.pause());
        }
        request.stage = SurfaceTimeTransitionStage::WaitingForPause;
        request.stageDeadline = nowClock + surfaceTimeTransitionPauseTimeout;
        return SurfaceTimeTransitionStepResult{.stateChanged = true};
    }

    if (status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        if (auto entered = runController.enterDayTime(); !entered) {
            request = {};
            return std::unexpected(std::move(entered.error()));
        }
        request.stage = SurfaceTimeTransitionStage::WaitingForDayTimeMode;
        request.stageDeadline = nowClock + surfaceTimeTransitionModeTimeout;
        return SurfaceTimeTransitionStepResult{.stateChanged = true};
    }

    auto dispatched = detail::dispatchDayTimeAdvanceStage(request, runController, *status.snapshot, surfaceActive,
                                                          currentLocalElapsedSeconds, nowClock);
    if (dispatched.failed) {
        std::string error = std::move(dispatched.errorMessage);
        request = {};
        return std::unexpected(std::move(error));
    }
    return dispatched;
}

} // namespace derivean::engine::surfaceSession
