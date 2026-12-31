#pragma once

#include "local-socket/service/LocalJsonRpcTransport.hpp"
#include "mcp/schema/SandboxMcpTools.hpp"

#include <filesystem>

namespace derivean::sandbox {

// Single-client local JSON-RPC MCP server for @sandbox backed by @render's LocalJsonRpcTransport.
class SandboxMcpServer final {
  public:
    [[nodiscard]] bool open();

    [[nodiscard]] const std::filesystem::path& privateDirectory() const noexcept {
        return transport_.privateDirectory();
    }

    void poll(const SandboxMcpTools& tools);

  private:
    [[nodiscard]] bool serveConnectedClient(const SandboxMcpTools& tools);

    render::localSocket::LocalJsonRpcTransport transport_{};
    bool sessionInitialized_ = false;
};

} // namespace derivean::sandbox
