#pragma once

#include "scene/service/SandboxWorldController.hpp"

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
    std::function<nlohmann::json(bool hideUserInterface)> captureScreenshot;
    std::function<std::expected<nlohmann::json, std::string>(const nlohmann::json&)> inspectSurfacePoint;
};

} // namespace derivean::sandbox
