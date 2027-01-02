#pragma once

#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "planet-view/schema/View.hpp"
#include "planet/schema/PlanetPresentationPreferences.hpp"

#include <cstdint>

namespace derivean::application {

struct PlanetViewportState {
    engine::planetView::View view{};
    std::uint64_t viewRunIdentity = 0U;
    bool inspectorVisible = false;
    bool performanceOverlayVisible = false;
    bool clayGeometryMode = false;
    bool guideVisible = false;
    bool fastGenerationMode = true;
    PlanetPresentationPreferences presentation{};
    DesktopFramePacingTelemetry framePacingTelemetry{};
    DesktopDisplayOutputTelemetry displayOutputTelemetry{};
    engine::frameProfiler::FrameProfilerSnapshot frameProfilerSnapshot{};
    std::uint32_t widthPixels = 1440U;
    std::uint32_t heightPixels = 900U;
    float pixelDensity = 1.0f;
};

} // namespace derivean::application
