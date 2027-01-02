#pragma once

#include "desktop/constant/DesktopFramePacingConstants.hpp"
#include "desktop/schema/DesktopPowerSupplyState.hpp"
#include "device/schema/FramePacingPolicy.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::application {

// Rolling 120-sample ring buffer tracking absolute deviation from the active target frame interval.
struct DesktopFramePacingJitterRingBuffer {
    std::array<double, framePacingJitterSampleCapacity> jitterDeviationsMilliseconds{};
    std::size_t nextWriteIndex = 0U;
    std::size_t sampleCount = 0U;
    double ninetyFifthPercentileJitterMilliseconds = 0.0;
    double ninetyNinthPercentileJitterMilliseconds = 0.0;
};

// Stateful deadline scheduler and rolling jitter tracker for the two-stage hybrid precision frame pacer.
struct DesktopPrecisionFramePacerState {
    std::uint64_t nextFrameDeadlineNanoseconds = 0ULL;
    std::uint64_t lastPresentedFrameNanoseconds = 0ULL;
    std::uint64_t activeTargetIntervalNanoseconds = 0ULL;
    bool hasDeadline = false;
    bool hasLastPresentedFrame = false;
    DesktopFramePacingJitterRingBuffer jitterRingBuffer{};
};

// Main-loop state coordinating display refresh updates, power polling, interactive input wake, and quiet throttling.
struct DesktopFramePacingControllerState {
    DesktopPrecisionFramePacerState precisionPacer{};
    DesktopPowerStatus powerStatus{};
    std::uint64_t lastPowerPollNanoseconds = 0ULL;
    std::uint64_t lastInteractiveInputNanoseconds = 0ULL;
    std::uint64_t nextQuietDrawDeadlineNanoseconds = 0ULL;
    bool hasPowerPoll = false;
    bool hasInteractiveInput = false;
    bool hasQuietDrawDeadline = false;
    render::device::QuietThrottleState previousThrottleState = render::device::QuietThrottleState::Active;
};

} // namespace derivean::application
