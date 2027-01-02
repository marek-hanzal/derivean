// Standalone translation unit verification fixture compiled with -DDERIVEAN_ENABLE_FRAME_PROFILER=0 to prove
// DERIVEAN_PROFILE_SCOPE, DERIVEAN_PROFILE_GPU_ZONE, DERIVEAN_PROFILE_WORK_QUEUE_ACTIVITY, ScopedFrameProfilerZone,
// and ScopedProfilerFrame emit exact zero extra instructions, zero stack bytes, and zero zone data symbols.
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"

#include <cstdint>
#include <type_traits>

static_assert(!derivean::engine::frameProfiler::frameProfilerCompileTimeEnabled);
static_assert(std::is_empty_v<derivean::engine::frameProfiler::FrameProfilerZoneDescriptor>);
static_assert(std::is_trivial_v<derivean::engine::frameProfiler::FrameProfilerZoneDescriptor>);
static_assert(std::is_empty_v<derivean::engine::frameProfiler::ScopedFrameProfilerZone>);
static_assert(std::is_trivially_destructible_v<derivean::engine::frameProfiler::ScopedFrameProfilerZone>);
static_assert(std::is_empty_v<derivean::engine::frameProfiler::ScopedProfilerFrame>);
static_assert(std::is_trivially_destructible_v<derivean::engine::frameProfiler::ScopedProfilerFrame>);
static_assert(std::is_empty_v<derivean::engine::frameProfiler::ScopedWorkQueueActivity>);
static_assert(std::is_trivially_destructible_v<derivean::engine::frameProfiler::ScopedWorkQueueActivity>);

extern "C" std::uint64_t deriveanUnprofiledBaselineKernel(std::uint64_t leftOperand,
                                                        std::uint64_t rightOperand) noexcept {
    return (leftOperand * 3ULL) + rightOperand;
}

extern "C" std::uint64_t deriveanDisabledProfilerKernel(std::uint64_t leftOperand,
                                                        std::uint64_t rightOperand) noexcept {
    derivean::engine::frameProfiler::ScopedProfilerFrame disabledFrame;
    DERIVEAN_PROFILE_SCOPE("ZeroOverheadCpuZoneLiteralMustNotAppearInBinary");
    DERIVEAN_PROFILE_GPU_ZONE("ZeroOverheadGpuZoneLiteralMustNotAppearInBinary", 2.5);
    DERIVEAN_PROFILE_WORK_QUEUE_ACTIVITY(8U);
    const derivean::engine::frameProfiler::ScopedFrameProfilerZone explicitGuard{
        derivean::engine::frameProfiler::makeCompileTimeZoneDescriptor("ExplicitZoneMustNotAppearInBinary")};
    static_cast<void>(explicitGuard);
    disabledFrame.commit();
    return (leftOperand * 3ULL) + rightOperand;
}
