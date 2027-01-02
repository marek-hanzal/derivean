#pragma once

#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <cstdint>
#include <string_view>

namespace derivean::application::ui {

struct PerformanceOverlayContext {
    bool surfaceModeActive = false;
    bool hasPlanet = false;
    bool clayGeometryMode = false;
    std::uint64_t planetSeed = 0U;
    std::uint32_t renderWidthPixels = 0U;
    std::uint32_t renderHeightPixels = 0U;
    std::uint32_t internalRenderWidthPixels = 0U;
    std::uint32_t internalRenderHeightPixels = 0U;
    float temporalRenderScale = 1.0f;
    render::temporalSuperResolution::TemporalResolutionMode temporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Native;
    std::uint32_t brickPoolUsedCount = 0U;
    std::uint32_t brickPoolCapacityCount = 0U;
    std::uint32_t activeMeshletCount = 0U;
    std::uint32_t activeSurfelCount = 0U;
    std::string_view dominantArchetypeLabel{};
    std::string_view buildCommitShortHash{};
    DesktopFramePacingTelemetry framePacing{};
    DesktopDisplayOutputTelemetry displayOutput{};
    engine::frameProfiler::FrameProfilerSnapshot frameProfiler{};
};

} // namespace derivean::application::ui
