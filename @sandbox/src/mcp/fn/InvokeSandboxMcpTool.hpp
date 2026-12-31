#pragma once

#include "mcp/schema/SandboxMcpTools.hpp"

#include <nlohmann/json.hpp>

namespace derivean::sandbox {

[[nodiscard]] nlohmann::json invokeSandboxMcpTool(const nlohmann::json& parameters, const SandboxMcpTools& tools);

} // namespace derivean::sandbox
