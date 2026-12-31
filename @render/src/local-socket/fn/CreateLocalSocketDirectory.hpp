#pragma once

#include <filesystem>

namespace derivean::render::localSocket {

// Creates a user-private directory for a local MCP domain socket discovered by derivean_mcp.py / mcp_bridge.py.
[[nodiscard]] std::filesystem::path createLocalSocketDirectory();

} // namespace derivean::render::localSocket
