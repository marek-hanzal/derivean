#include "mcp/service/McpSession.hpp"

#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/HandleMcpRequest.hpp"

#include <string>
#include <string_view>

namespace derivean::application {

bool McpSession::open() {
    return transport.open();
}

nlohmann::json McpSession::capture(const PresentedFrame& frame) {
    auto metadata = archive.save(frame, transport.privateDirectory());
    // Copy the submitted identity before another frame or a worker publication can change the live readings.
    if (!metadata.is_null()) {
        const auto& identity = *frame.identity();
        if (identity.planet && identity.planet->status.phase != engine::planetRun::Phase::empty) {
            metadata.update(describePlanetFrame(*identity.planet, identity.frameNumber));
        }
    }
    return metadata;
}

void McpSession::poll(const McpTools& tools) {
    if (transport.connected() && !serve(tools)) {
        transport.disconnectAndReset();
        reply = nullptr;
        initialized = false;
    }
    transport.acceptIfDisconnected();
}

bool McpSession::serve(const McpTools& tools) {
    const auto tryQueuePendingReply = [&]() -> bool {
        if (reply.is_null()) {
            return true;
        }
        const auto finished = archive.finish();
        if (!finished) {
            return false;
        }
        if (!*finished) {
            reply["result"] = {
                {"isError", true},
                {"content", nlohmann::json::array({{{"type", "text"}, {"text", "Could not save local screenshot."}}})}};
        }
        transport.queueReplyLine(reply.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace));
        reply = nullptr;
        return true;
    };

    if (!tryQueuePendingReply()) {
        return true;
    }

    std::string line;
    bool oversized = false;
    const auto status = transport.pollLine(line, oversized);
    if (status == render::localSocket::LinePollStatus::Disconnected) {
        return false;
    }
    if (status == render::localSocket::LinePollStatus::Idle) {
        return true;
    }
    reply = handleMcpRequest(oversized ? std::string_view{} : std::string_view{line}, tools, initialized);
    static_cast<void>(tryQueuePendingReply());
    return true;
}

} // namespace derivean::application
