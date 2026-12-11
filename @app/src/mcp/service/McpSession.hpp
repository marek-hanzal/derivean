#pragma once

#include "frame-capture/service/FrameArchive.hpp"
#include "mcp-socket/service/McpSocket.hpp"

#include <chrono>
#include <optional>
#include <string>

namespace derivean::application {

struct McpTools;

class McpSession {
  public:
    [[nodiscard]] bool open();

    [[nodiscard]] nlohmann::json capture(const PresentedFrame& frame) {
        return archive.save(frame, socket.privateDirectory());
    }

    void poll(const McpTools& tools);

  private:
    [[nodiscard]] bool serve(const McpTools& tools);
    McpSocket socket;
    FrameArchive archive;
    nlohmann::json reply;
    std::size_t sent = 0;
    std::string input;
    std::string pendingReply;
    std::optional<std::chrono::steady_clock::time_point> stalledSince;
    bool discardingLine = false;
    bool initialized = false;
};

} // namespace derivean::application
