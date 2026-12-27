#pragma once

#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <chrono>
#include <cstdint>
#include <optional>
#include <string>

namespace derivean::engine::surfaceSession {

enum class SurfaceTimeTransitionKind : std::uint8_t {
    None = 0U,
    DayTimeJump = 1U,
    WatchUpcomingBolide = 2U,
};

enum class SurfaceTimeTransitionStage : std::uint8_t {
    Idle = 0U,
    WaitingForPause = 1U,
    WaitingForDayTimeMode = 2U,
    WaitingForDayTimeAdvance = 3U,
    ReadyToFinalize = 4U,
    Completed = 5U,
    Failed = 6U,
};

// Non-blocking state machine tracking multi-stage pause -> enterDayTime -> advanceDayTime transitions for
// interactive 3D surface Day-Time jumps and incoming-bolide lookout watches without ever sleeping the UI thread.
struct SurfaceTimeTransitionRequest {
    SurfaceTimeTransitionKind kind = SurfaceTimeTransitionKind::None;
    SurfaceTimeTransitionStage stage = SurfaceTimeTransitionStage::Idle;
    std::uint64_t initialRunIdentity = 0U;
    std::uint64_t previousRevision = 0U;
    std::int64_t requestedJumpSeconds = 0;
    double targetSubSecondRemainder = 0.0;
    std::optional<surfaceBolides::UpcomingBolideForecast> bolideForecast{};
    std::chrono::steady_clock::time_point stageDeadline{};
    std::string errorMessage{};

    [[nodiscard]] bool isActive() const noexcept {
        return stage == SurfaceTimeTransitionStage::WaitingForPause ||
               stage == SurfaceTimeTransitionStage::WaitingForDayTimeMode ||
               stage == SurfaceTimeTransitionStage::WaitingForDayTimeAdvance ||
               stage == SurfaceTimeTransitionStage::ReadyToFinalize;
    }
};

struct SurfaceTimeTransitionStepResult {
    bool stateChanged = false;
    bool readyToFinalize = false;
    bool failed = false;
    std::string errorMessage{};
};

} // namespace derivean::engine::surfaceSession
