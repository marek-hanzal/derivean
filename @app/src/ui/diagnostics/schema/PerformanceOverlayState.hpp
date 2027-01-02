#pragma once

#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"
#include "ui/diagnostics/schema/PerformanceFrameRingBuffer.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayLines.hpp"

#include <chrono>
#include <cstdint>

namespace derivean::application::ui {

struct PerformanceOverlayState {
    PerformanceFrameRingBuffer ringBuffer{};
    std::chrono::steady_clock::time_point lastFrameSubmittedClock{};
    bool hasLastFrameSubmittedClock = false;
    double lastOverlayAndSubmitMilliseconds = 0.0;
    std::uint64_t lastDomRefreshNanoseconds = 0U;
    bool needsImmediateDomRefresh = true;
    std::uint32_t archetypeDelaunayTriangleHint = 0U;
    bool lastContextSurfaceModeActive = false;
    bool lastContextHasPlanet = false;
    bool lastContextClayGeometryMode = false;
    std::uint64_t lastContextPlanetSeed = 0U;
    std::uint32_t lastContextRenderWidthPixels = 0U;
    std::uint32_t lastContextRenderHeightPixels = 0U;
    std::uint32_t lastContextInternalRenderWidthPixels = 0U;
    std::uint32_t lastContextInternalRenderHeightPixels = 0U;
    render::temporalSuperResolution::TemporalResolutionMode lastContextTemporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Native;
    PerformanceOverlayLines displayedLines{};
};

} // namespace derivean::application::ui
