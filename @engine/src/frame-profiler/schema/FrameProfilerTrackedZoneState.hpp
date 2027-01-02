#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerZoneDomain.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <array>
#include <cstdint>
#include <string_view>

namespace derivean::engine::frameProfiler {

// Per-zone rolling history ring entry owned by FrameProfilerSession (fixed static capacity, zero heap allocations).
struct FrameProfilerTrackedZoneState {
    stringIdentifier::StringIdentifier zoneIdentifier{};
    std::string_view zoneName{};
    FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu;
    std::array<double, frameProfilerZoneHistoryCapacity> durationHistoryMilliseconds{};
    std::uint32_t historyWriteIndex = 0U;
    std::uint32_t historySampleCount = 0U;
    std::uint32_t lastFrameCallCount = 0U;
    double lastFrameMilliseconds = 0.0;
    double maximumMilliseconds = 0.0;
};

// Scratch accumulator for single-frame GPU zone samples before merging into rolling histories.
struct FrameProfilerZoneAccumulator {
    stringIdentifier::StringIdentifier zoneIdentifier{};
    std::string_view zoneName{};
    FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu;
    std::uint64_t totalNanoseconds = 0U;
    std::uint32_t callCount = 0U;
};

} // namespace derivean::engine::frameProfiler
