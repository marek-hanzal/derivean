#include "device/fn/GpuCommandCounters.hpp"

namespace derivean::render::device {
namespace {

thread_local GpuCommandCounters currentThreadGpuCommandCounters{};

} // namespace

void resetCurrentThreadGpuCommandCounters() noexcept {
    currentThreadGpuCommandCounters = {};
}

GpuCommandCounters readCurrentThreadGpuCommandCounters() noexcept {
    return currentThreadGpuCommandCounters;
}

void recordGpuDrawCall(std::uint32_t drawCount) noexcept {
    currentThreadGpuCommandCounters.drawCallCount += drawCount;
}

} // namespace derivean::render::device
