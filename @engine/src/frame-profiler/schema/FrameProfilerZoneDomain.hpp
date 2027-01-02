#pragma once

#include <cstdint>

namespace derivean::engine::frameProfiler {

enum class FrameProfilerZoneDomain : std::uint8_t {
    Cpu = 0U,
    Gpu = 1U,
};

} // namespace derivean::engine::frameProfiler
