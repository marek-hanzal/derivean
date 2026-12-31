#pragma once

#include "scene/service/SandboxWorldController.hpp"

#include <functional>
#include <nlohmann/json.hpp>

namespace derivean::sandbox {

struct SandboxMcpTools {
    SandboxWorldController& world;
    bool headless = false;
    std::function<bool()> isSidebarVisible;
    std::function<void(bool)> setSidebarVisible;
    std::function<nlohmann::json(bool hideUserInterface)> captureScreenshot;
};

} // namespace derivean::sandbox
