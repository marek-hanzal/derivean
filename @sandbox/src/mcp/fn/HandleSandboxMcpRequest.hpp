#pragma once

#include "mcp/schema/SandboxMcpTools.hpp"

#include <nlohmann/json_fwd.hpp>
#include <string_view>

namespace derivean::sandbox {

[[nodiscard]] nlohmann::json handleSandboxMcpRequest(std::string_view requestLine, const SandboxMcpTools& tools,
                                                     bool& sessionInitialized);

} // namespace derivean::sandbox
