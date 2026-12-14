#include "mcp/service/McpSession.hpp"

#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/HandleMcpRequest.hpp"

#include <array>
#include <cstdio>
#include <string_view>

namespace derivean::application {

bool McpSession::open() {
    return socket.open();
}

nlohmann::json McpSession::capture(const PresentedFrame& frame) {
    auto metadata = archive.save(frame, socket.privateDirectory());
    // Copy the submitted identity before another frame or a worker publication can change the live readings.
    if (!metadata.is_null()) {
        const auto& identity = *frame.identity();
        if (identity.planet && identity.planet->status.phase != engine::planetRun::Phase::empty) {
            metadata.update(describePlanetFrame(*identity.planet, identity.frameNumber));
            if (identity.planet->localTerrain && identity.frameMilliseconds) {
                metadata["localTerrain"]["frameMilliseconds"] = *identity.frameMilliseconds;
            }
        }
    }
    return metadata;
}

void McpSession::poll(const McpTools& tools) {
    if (socket.connected() && !serve(tools)) {
        socket.disconnect();
        sent = 0;
        input.clear();
        pendingReply.clear();
        reply = nullptr;
        stalledSince.reset();
        discardingLine = false;
        initialized = false;
    }
    if (!socket.connected()) {
        socket.acceptConnection();
    }
}

bool McpSession::serve(const McpTools& tools) {
    constexpr std::size_t maximumLineBytes = 32 * 1024;
    if (!reply.is_null()) {
        const auto finished = archive.finish();
        if (!finished) {
            return true;
        }
        if (!*finished) {
            reply["result"] = {
                {"isError", true},
                {"content", nlohmann::json::array({{{"type", "text"}, {"text", "Could not save local screenshot."}}})}};
        }
        pendingReply = reply.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
        pendingReply.push_back('\n');
        reply = nullptr;
    }
    if (!pendingReply.empty()) {
        const auto written = socket.send(std::string_view(pendingReply).substr(sent));
        if (written < 0) {
            return false;
        }
        if (written == 0) {
            const auto now = std::chrono::steady_clock::now();
            if (!stalledSince) {
                stalledSince = now;
            }
            return now - *stalledSince < std::chrono::seconds(10);
        }
        stalledSince.reset();
        sent += static_cast<std::size_t>(written);
        if (sent < pendingReply.size()) {
            return true;
        }
        sent = 0;
        pendingReply.clear();
    }

    auto newline = input.find('\n');
    if (newline == std::string::npos) {
        std::array<char, 4096> chunk;
        const auto received = socket.receive(chunk);
        if (received == 0) {
            // Reject contenders only after draining any bytes and EOF of a previous connection.
            socket.acceptConnection();
            return true;
        }
        if (received < 0) {
            return false;
        }
        input.append(chunk.data(), static_cast<std::size_t>(received));
        newline = input.find('\n');
    }
    if (newline == std::string::npos) {
        if (discardingLine || input.size() > maximumLineBytes) {
            discardingLine = true;
            input.clear();
        }
        return true;
    }

    const bool oversized = discardingLine || newline > maximumLineBytes;
    const auto line = oversized ? std::string_view{} : std::string_view(input).substr(0, newline);
    reply = handleMcpRequest(line, tools, initialized);
    input.erase(0, newline + 1);
    discardingLine = false;
    return true;
}

} // namespace derivean::application
