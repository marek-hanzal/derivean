#pragma once

#include <cstdint>
#include <filesystem>
#include <span>
#include <string_view>

namespace derivean::application {

// The listening endpoint belongs to the game. A connection belongs to one MCP client.
class McpSocket {
  public:
    McpSocket() = default;
    ~McpSocket();
    McpSocket(const McpSocket&) = delete;
    McpSocket& operator=(const McpSocket&) = delete;
    [[nodiscard]] bool open();

    [[nodiscard]] bool connected() const noexcept {
        return client != invalid;
    }

    [[nodiscard]] const std::filesystem::path& privateDirectory() const noexcept {
        return directory;
    }

    void acceptConnection() noexcept;
    void disconnect() noexcept;
    // Negative means disconnected, zero means would block.
    [[nodiscard]] int receive(std::span<char> bytes) const noexcept;
    [[nodiscard]] int send(std::string_view bytes) const noexcept;

  private:
#ifdef _WIN32
    using Handle = std::uintptr_t;
    bool started = false;
#else
    using Handle = int;
#endif
    static constexpr Handle invalid = static_cast<Handle>(-1);
    Handle listener = invalid;
    Handle client = invalid;
    std::filesystem::path directory;
    std::filesystem::path endpoint;
};

} // namespace derivean::application
