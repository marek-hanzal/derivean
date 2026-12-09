#pragma once

#include "mcp/type/McpTools.hpp"

#include <string_view>

namespace derivean::application {

nlohmann::json handleMcpRequest(std::string_view line, const McpTools& tools, bool& initialized);

} // namespace derivean::application
