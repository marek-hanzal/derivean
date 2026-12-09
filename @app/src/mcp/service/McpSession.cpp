#include "mcp/service/McpSession.hpp"

#include "mcp/fn/HandleMcpRequest.hpp"

#include <array>
#include <string_view>

namespace derivean::application {

bool McpSession::open() {
    return streams.open();
}

bool McpSession::poll(const McpTools& tools) {
    // Limit memory for a partial message and process at most one call per frame.
    constexpr std::size_t maximumLineBytes = 32 * 1024;
    if (!pendingReply.empty()) {
        const auto written = streams.write(pendingReply);
        if (written < 0) return false;
        pendingReply.erase(0, static_cast<std::size_t>(written));
        // A stopped reader must not keep the window alive after its input pipe disconnects.
        if (!pendingReply.empty()) return written > 0 || !streams.inputDisconnected();
    }

    auto newline = input.find('\n');
    if (newline == std::string::npos) {
        std::array<char, 4096> chunk;
        const auto received = streams.read(chunk);
        if (received <= 0) return received == 0;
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
    const auto reply = handleMcpRequest(line, tools, initialized);
    input.erase(0, newline + 1);
    discardingLine = false;
    if (!reply.is_null()) {
        pendingReply = reply.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
        pendingReply.push_back('\n');
    }
    return true;
}

} // namespace derivean::application
