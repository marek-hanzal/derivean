#pragma once

#include "local-socket/service/LocalSocketServer.hpp"

#include <chrono>
#include <cstddef>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::render::localSocket {

enum class LinePollStatus {
    Idle,
    LineReady,
    Disconnected,
};

// Non-blocking newline-delimited UTF-8 transport over LocalSocketServer (zero JSON dependency).
class LocalJsonRpcTransport {
  public:
    static constexpr std::size_t maximumLineBytes = 32U * 1024U;
    static constexpr std::size_t maximumOutgoingBytes = 4U * 1024U * 1024U;

    [[nodiscard]] bool open();

    [[nodiscard]] bool connected() const noexcept {
        return socket_.connected();
    }

    [[nodiscard]] const std::filesystem::path& privateDirectory() const noexcept {
        return socket_.privateDirectory();
    }

    [[nodiscard]] bool hasPendingOutboundBytes() const noexcept {
        return !pendingReply_.empty();
    }

    void queueReplyLine(std::string replyLine);
    // Flushes pending outbound bytes first; when clear, reads at most one complete line from the client.
    // Sets oversizedOut=true and clears lineOut when a received line exceeds maximumLineBytes.
    [[nodiscard]] LinePollStatus pollLine(std::string& lineOut, bool& oversizedOut);
    void acceptIfDisconnected() noexcept;
    void disconnectAndReset() noexcept;

  private:
    [[nodiscard]] bool flushPendingOutbound() noexcept;

    LocalSocketServer socket_;
    std::size_t sentBytes_ = 0U;
    std::string inputBuffer_;
    std::string pendingReply_;
    std::optional<std::chrono::steady_clock::time_point> stalledSince_;
    bool discardingOversizedLine_ = false;
    bool readClosed_ = false;
    bool outboundFailed_ = false;
};

} // namespace derivean::render::localSocket
