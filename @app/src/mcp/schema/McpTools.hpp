#pragma once

#include <functional>
#include <nlohmann/json.hpp>

namespace derivean::application {

class PlanetControl;

struct McpTools {
    PlanetControl& planet;
    bool headless;
    std::function<nlohmann::json()> screenshot;
};

} // namespace derivean::application
