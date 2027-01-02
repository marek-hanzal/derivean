#include "mcp/service/SandboxMcpServer.hpp"

#include "mcp/fn/HandleSandboxMcpRequest.hpp"

#include <nlohmann/json.hpp>
#include <string>
#include <string_view>

namespace derivean::sandbox {

bool SandboxMcpServer::open() {
    return transport_.open();
}

void SandboxMcpServer::poll(const SandboxMcpTools& tools) {
    if (transport_.connected() && !serveConnectedClient(tools)) {
        transport_.disconnectAndReset();
        sessionInitialized_ = false;
    }
    transport_.acceptIfDisconnected();
}

bool SandboxMcpServer::serveConnectedClient(const SandboxMcpTools& tools) {
    std::string incomingLine;
    bool oversized = false;
    const auto status = transport_.pollLine(incomingLine, oversized);
    if (status == render::localSocket::LinePollStatus::Disconnected) {
        return false;
    }
    if (status == render::localSocket::LinePollStatus::Idle) {
        return true;
    }

    const nlohmann::json reply = handleSandboxMcpRequest(
        oversized ? std::string_view{} : std::string_view{incomingLine}, tools, sessionInitialized_);
    if (!reply.is_null()) {
        transport_.queueReplyLine(reply.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace));
    }
    return true;
}

} // namespace derivean::sandbox
