#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerZoneDescriptor.hpp"
#include "frame-profiler/service/FrameProfiler.hpp"

#include <cstdint>
#include <type_traits>

namespace derivean::engine::frameProfiler {

#if DERIVEAN_ENABLE_FRAME_PROFILER

// RAII scoped CPU timing zone recording directly into the calling thread's lock-free 128-byte-aligned slot.
class ScopedFrameProfilerZone final {
  public:
    explicit ScopedFrameProfilerZone(FrameProfilerZoneDescriptor descriptor) noexcept
        : descriptor_(descriptor), startNanoseconds_(readProfilerClockNanoseconds()) {
    }

    ~ScopedFrameProfilerZone() noexcept {
        const std::uint64_t endNanoseconds = readProfilerClockNanoseconds();
        const std::uint64_t elapsedNanoseconds =
            endNanoseconds >= startNanoseconds_ ? (endNanoseconds - startNanoseconds_) : 0U;
        recordCpuZoneDurationNanoseconds(descriptor_, elapsedNanoseconds);
    }

    ScopedFrameProfilerZone(const ScopedFrameProfilerZone&) = delete;
    ScopedFrameProfilerZone& operator=(const ScopedFrameProfilerZone&) = delete;
    ScopedFrameProfilerZone(ScopedFrameProfilerZone&&) = delete;
    ScopedFrameProfilerZone& operator=(ScopedFrameProfilerZone&&) = delete;

  private:
    FrameProfilerZoneDescriptor descriptor_;
    std::uint64_t startNanoseconds_;
};

// Re-entrant RAII frame boundary guard committing rolling percentiles and top-N zones on exit unless cancelled.
class ScopedProfilerFrame final {
  public:
    explicit ScopedProfilerFrame(bool autoCommitOnExit = true) noexcept : commitOnExit_(autoCommitOnExit) {
        beginProfilerFrame();
    }

    ~ScopedProfilerFrame() noexcept {
        if (active_) {
            if (commitOnExit_) {
                endProfilerFrame();
            } else {
                cancelProfilerFrame();
            }
        }
    }

    void commit() noexcept {
        if (active_) {
            active_ = false;
            endProfilerFrame();
        }
    }

    void cancel() noexcept {
        if (active_) {
            active_ = false;
            cancelProfilerFrame();
        }
    }

    ScopedProfilerFrame(const ScopedProfilerFrame&) = delete;
    ScopedProfilerFrame& operator=(const ScopedProfilerFrame&) = delete;
    ScopedProfilerFrame(ScopedProfilerFrame&&) = delete;
    ScopedProfilerFrame& operator=(ScopedProfilerFrame&&) = delete;

  private:
    bool active_ = true;
    bool commitOnExit_ = true;
};

// RAII WorkQueue utilization guard tracking active worker time without modifying frozen @core::WorkQueue.
class ScopedWorkQueueActivity final {
  public:
    explicit ScopedWorkQueueActivity(std::uint32_t activeThreadCount) noexcept
        : activeThreadCount_(activeThreadCount), startNanoseconds_(readProfilerClockNanoseconds()) {
        if (activeThreadCount_ > 0U) {
            beginGlobalWorkQueueActivity(activeThreadCount_);
        }
    }

    ~ScopedWorkQueueActivity() noexcept {
        if (activeThreadCount_ > 0U) {
            const std::uint64_t endNanoseconds = readProfilerClockNanoseconds();
            const std::uint64_t elapsedNanoseconds =
                endNanoseconds >= startNanoseconds_ ? (endNanoseconds - startNanoseconds_) : 0U;
            endGlobalWorkQueueActivity(activeThreadCount_, elapsedNanoseconds);
        }
    }

    ScopedWorkQueueActivity(const ScopedWorkQueueActivity&) = delete;
    ScopedWorkQueueActivity& operator=(const ScopedWorkQueueActivity&) = delete;
    ScopedWorkQueueActivity(ScopedWorkQueueActivity&&) = delete;
    ScopedWorkQueueActivity& operator=(ScopedWorkQueueActivity&&) = delete;

  private:
    std::uint32_t activeThreadCount_;
    std::uint64_t startNanoseconds_;
};

#define DERIVEAN_FRAME_PROFILER_JOIN_TOKENS_INNER(leftToken, rightToken) leftToken##rightToken
#define DERIVEAN_FRAME_PROFILER_JOIN_TOKENS(leftToken, rightToken)                                                     \
    DERIVEAN_FRAME_PROFILER_JOIN_TOKENS_INNER(leftToken, rightToken)

#define DERIVEAN_PROFILE_SCOPE(zoneLiteral)                                                                            \
    const ::derivean::engine::frameProfiler::ScopedFrameProfilerZone DERIVEAN_FRAME_PROFILER_JOIN_TOKENS(              \
        deriveanScopedFrameProfilerZone_, __LINE__) {                                                                  \
        ::derivean::engine::frameProfiler::makeCompileTimeZoneDescriptor(zoneLiteral)                                  \
    }

#define DERIVEAN_PROFILE_GPU_ZONE(zoneLiteral, durationMilliseconds)                                                   \
    ::derivean::engine::frameProfiler::recordGpuZoneDurationMilliseconds(                                              \
        ::derivean::engine::frameProfiler::makeCompileTimeZoneDescriptor(                                              \
            zoneLiteral, ::derivean::engine::frameProfiler::FrameProfilerZoneDomain::Gpu),                             \
        (durationMilliseconds))

#define DERIVEAN_PROFILE_WORK_QUEUE_ACTIVITY(threadCount)                                                              \
    const ::derivean::engine::frameProfiler::ScopedWorkQueueActivity DERIVEAN_FRAME_PROFILER_JOIN_TOKENS(              \
        deriveanScopedWorkQueueActivity_, __LINE__) {                                                                  \
        static_cast<std::uint32_t>(threadCount)                                                                        \
    }

#else

// Exact zero-instruction, zero-stack-byte, trivially destructible compile-out guards when disabled.
class ScopedFrameProfilerZone final {
  public:
    constexpr ScopedFrameProfilerZone() noexcept = default;

    constexpr explicit ScopedFrameProfilerZone(FrameProfilerZoneDescriptor) noexcept {
    }

    constexpr ~ScopedFrameProfilerZone() noexcept = default;

    ScopedFrameProfilerZone(const ScopedFrameProfilerZone&) = delete;
    ScopedFrameProfilerZone& operator=(const ScopedFrameProfilerZone&) = delete;
    ScopedFrameProfilerZone(ScopedFrameProfilerZone&&) = delete;
    ScopedFrameProfilerZone& operator=(ScopedFrameProfilerZone&&) = delete;
};

class ScopedProfilerFrame final {
  public:
    constexpr explicit ScopedProfilerFrame(bool = true) noexcept {
    }

    constexpr ~ScopedProfilerFrame() noexcept = default;

    constexpr void commit() noexcept {
    }

    constexpr void cancel() noexcept {
    }

    ScopedProfilerFrame(const ScopedProfilerFrame&) = delete;
    ScopedProfilerFrame& operator=(const ScopedProfilerFrame&) = delete;
    ScopedProfilerFrame(ScopedProfilerFrame&&) = delete;
    ScopedProfilerFrame& operator=(ScopedProfilerFrame&&) = delete;
};

class ScopedWorkQueueActivity final {
  public:
    constexpr ScopedWorkQueueActivity() noexcept = default;

    constexpr explicit ScopedWorkQueueActivity(std::uint32_t) noexcept {
    }

    constexpr ~ScopedWorkQueueActivity() noexcept = default;

    ScopedWorkQueueActivity(const ScopedWorkQueueActivity&) = delete;
    ScopedWorkQueueActivity& operator=(const ScopedWorkQueueActivity&) = delete;
    ScopedWorkQueueActivity(ScopedWorkQueueActivity&&) = delete;
    ScopedWorkQueueActivity& operator=(ScopedWorkQueueActivity&&) = delete;
};

static_assert(std::is_empty_v<ScopedFrameProfilerZone>);
static_assert(std::is_trivially_destructible_v<ScopedFrameProfilerZone>);
static_assert(std::is_empty_v<ScopedProfilerFrame>);
static_assert(std::is_trivially_destructible_v<ScopedProfilerFrame>);
static_assert(std::is_empty_v<ScopedWorkQueueActivity>);
static_assert(std::is_trivially_destructible_v<ScopedWorkQueueActivity>);

#define DERIVEAN_PROFILE_SCOPE(zoneLiteral) ((void)0)
#define DERIVEAN_PROFILE_GPU_ZONE(zoneLiteral, durationMilliseconds) ((void)0)
#define DERIVEAN_PROFILE_WORK_QUEUE_ACTIVITY(threadCount) ((void)0)

#endif

} // namespace derivean::engine::frameProfiler
