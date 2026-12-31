#pragma once

#include "scene/schema/SandboxLightingPreset.hpp"

#include <cstddef>
#include <functional>

namespace derivean::sandbox {

struct SandboxInterfaceCallbacks {
    std::function<void(std::size_t)> onSelectScene;
    std::function<void(SandboxLightingPreset)> onSelectLightingPreset;
    std::function<void()> onAdvanceSolarHour;
    std::function<void()> onToggleLiveTime;
    std::function<void()> onToggleFlight;
    std::function<void()> onCycleFlashlight;
    std::function<void()> onToggleClayGeometryMode;
    std::function<void()> onResetPose;
    std::function<void()> onCaptureScreenshot;
};

} // namespace derivean::sandbox
