#pragma once

#include "frame-profiler/schema/FrameProfilerZoneDomain.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstdint>
#include <string_view>
#include <type_traits>

namespace derivean::engine::frameProfiler {

// Fixed-size, trivially copyable rolling timing summary for a single CPU or GPU profiler zone.
struct FrameProfilerZoneSummary {
    stringIdentifier::StringIdentifier zoneIdentifier{};
    std::string_view zoneName{};
    FrameProfilerZoneDomain domain = FrameProfilerZoneDomain::Cpu;
    std::uint32_t lastFrameCallCount = 0U;
    std::uint32_t rollingSampleCount = 0U;
    double lastFrameMilliseconds = 0.0;
    double fiftiethPercentileMilliseconds = 0.0;
    double ninetyNinthPercentileMilliseconds = 0.0;
    double maximumMilliseconds = 0.0;
};

static_assert(std::is_trivially_copyable_v<FrameProfilerZoneSummary>);

} // namespace derivean::engine::frameProfiler
