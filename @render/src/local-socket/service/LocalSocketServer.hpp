#pragma once

#include <cstdint>
#include <filesystem>
#include <span>
#include <string_view>

namespace derivean::render::localSocket {

// Non-blocking private AF_UNIX stream socket server serving one authenticated local client at a time.
class LocalSocketServer {
  public:
    LocalSocketServer() = default;
    ~LocalSocketServer();
    LocalSocketServer(const LocalSocketServer&) = delete;
    LocalSocketServer& operator=(const LocalSocketServer&) = delete;

    [[nodiscard]] bool open();

    [[nodiscard]] bool connected() const noexcept {
        return clientHandle_ != invalidHandle;
    }

    [[nodiscard]] const std::filesystem::path& privateDirectory() const noexcept {
        return directoryPath_;
    }

    void acceptConnection() noexcept;
    void disconnect() noexcept;
    // Receive: positive bytes read, 0 would block, -1 peer closed write half (EOF), -2 socket error.
    // Send: positive bytes written, 0 would block, negative disconnected/error.
    [[nodiscard]] int receive(std::span<char> destinationBytes) const noexcept;
    [[nodiscard]] int send(std::string_view sourceBytes) const noexcept;

  private:
#ifdef _WIN32
    using SocketHandle = std::uintptr_t;
    bool winsockStarted_ = false;
#else
    using SocketHandle = int;
#endif
    static constexpr SocketHandle invalidHandle = static_cast<SocketHandle>(-1);
    SocketHandle listenerHandle_ = invalidHandle;
    SocketHandle clientHandle_ = invalidHandle;
    std::filesystem::path directoryPath_;
    std::filesystem::path endpointPath_;
};

} // namespace derivean::render::localSocket
