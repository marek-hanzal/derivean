#pragma once

#include "mcp/schema/McpTools.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {

// Dispatches a validated tools/call parameter object. Returns JSON null for an unknown tool outside the game namespace.
[[nodiscard]] nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools);

} // namespace derivean::application
