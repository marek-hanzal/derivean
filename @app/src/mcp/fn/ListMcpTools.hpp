#pragma once

#include "mcp/schema/McpTools.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] nlohmann::json listMcpTools(const McpTools& tools);

} // namespace derivean::application
