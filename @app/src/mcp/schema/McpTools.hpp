#pragma once

#include <functional>
#include <nlohmann/json.hpp>

namespace derivean::application {

struct McpTools {
    std::function<nlohmann::json()> readState;
    std::function<nlohmann::json()> screenshot;
};

} // namespace derivean::application
