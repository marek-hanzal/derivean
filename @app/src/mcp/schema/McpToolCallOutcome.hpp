#pragma once

#include <nlohmann/json.hpp>

#include <optional>
#include <string>

namespace derivean::application {

struct McpToolCallOutcome {
    nlohmann::json structuredContent{};
    std::optional<std::string> errorMessage{};
};

} // namespace derivean::application
