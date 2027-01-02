#pragma once

#include "checklist/schema/SandboxChecklistStatus.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"
#include "scene/service/SandboxWorldController.hpp"

#include <cstddef>
#include <expected>
#include <functional>
#include <nlohmann/json_fwd.hpp>
#include <string>

namespace derivean::sandbox {

struct SandboxMcpTools {
    SandboxWorldController& world;
    bool headless = false;
    std::function<bool()> isSidebarVisible;
    std::function<void(bool)> setSidebarVisible;
    std::function<SandboxDrawerTab()> activeDrawerTab;
    std::function<void(SandboxDrawerTab)> setActiveDrawerTab;
    std::function<SandboxWorldController::Result(std::size_t, std::size_t, bool)> selectChecklistItem;
    std::function<SandboxWorldController::Result(std::size_t, SandboxChecklistStatus, bool)> setChecklistItemStatus;
    std::function<render::device::SwapchainColorSpaceConfiguration()> displayColorSpace;
    std::function<void(render::device::HighDynamicRangePreference)> setHighDynamicRangePreference;
    std::function<void()> synchronizeDisplayPreference;
    std::function<nlohmann::json(bool hideUserInterface)> captureScreenshot;
    std::function<std::expected<nlohmann::json, std::string>(const nlohmann::json&)> inspectSurfacePoint;
};

} // namespace derivean::sandbox
