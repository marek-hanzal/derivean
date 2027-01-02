#pragma once

#include "checklist/schema/SandboxChecklistStatus.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <cstddef>
#include <functional>

namespace derivean::sandbox {

struct SandboxInterfaceCallbacks {
    std::function<void(SandboxDrawerTab)> onSelectDrawerTab;
    std::function<void(std::size_t)> onSelectScene;
    std::function<void(std::size_t)> onSelectChecklistItem;
    std::function<void(std::size_t)> onSelectChecklistVariant;
    std::function<void(std::size_t, SandboxChecklistStatus)> onSetChecklistItemStatus;
    std::function<void(std::size_t)> onCycleChecklistItemStatus;
    std::function<void(int)> onNavigateChecklistDelta;
    std::function<void()> onResetChecklistStatuses;
    std::function<void(SandboxLightingPreset)> onSelectLightingPreset;
    std::function<void(SandboxWeatherPreset)> onSelectWeatherPreset;
    std::function<void()> onAdvanceSolarHour;
    std::function<void()> onToggleLiveTime;
    std::function<void()> onToggleFlight;
    std::function<void()> onCycleFlashlight;
    std::function<void()> onToggleClayGeometryMode;
    std::function<void()> onToggleHighDynamicRangePreference;
    std::function<void()> onResetPose;
    std::function<void()> onCaptureScreenshot;
    std::function<void()> onCloseSurfaceInspector;
    std::function<void()> onCopySurfaceInspector;
};

} // namespace derivean::sandbox
