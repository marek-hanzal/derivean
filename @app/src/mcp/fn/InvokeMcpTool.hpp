#pragma once

#include "mcp/schema/McpTools.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

// Dispatches a validated tools/call parameter object. Returns JSON null when the tool is unknown.
[[nodiscard]] nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools);

} // namespace derivean::application
