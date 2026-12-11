#include "mcp-socket/service/McpSocket.hpp"

#include "mcp-socket/fn/CreateMcpDirectory.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <exception>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <winsock2.h>

#include <afunix.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>
#endif

namespace derivean::application {
namespace {
#ifdef _WIN32
bool configureSocket(SOCKET handle) {
    u_long enabled = 1;
    return ioctlsocket(handle, FIONBIO, &enabled) == 0;
}

void closeSocket(SOCKET handle) {
    closesocket(handle);
}

bool retryLater() {
    const int error = WSAGetLastError();
    return error == WSAEWOULDBLOCK || error == WSAEINTR;
}
#else
bool configureSocket(int handle) {
    const int enabled = 1;
    return fcntl(handle, F_SETFD, FD_CLOEXEC) == 0 && fcntl(handle, F_SETFL, O_NONBLOCK) == 0 &&
           setsockopt(handle, SOL_SOCKET, SO_NOSIGPIPE, &enabled, sizeof(enabled)) == 0;
}

void closeSocket(int handle) {
    close(handle);
}

bool retryLater() {
    return errno == EAGAIN || errno == EWOULDBLOCK || errno == EINTR;
}
#endif

int transferCount(int count) {
    if (count < 0 && retryLater()) {
        return 0;
    }
    return count > 0 ? count : -1;
}
} // namespace

McpSocket::~McpSocket() {
    disconnect();
    if (listener != invalid) {
        closeSocket(listener);
    }
    std::error_code error;
    if (!endpoint.empty()) {
        std::filesystem::remove(endpoint, error);
    }
    if (!directory.empty() && !std::filesystem::remove(directory, error) && error) {
        std::fprintf(stderr, "[mcp] Endpoint cleanup failed (%d).\n", error.value());
    }
#ifdef _WIN32
    if (started) {
        WSACleanup();
    }
#endif
}

bool McpSocket::open() try {
#ifdef _WIN32
    WSADATA data{};
    started = WSAStartup(MAKEWORD(2, 2), &data) == 0;
    if (!started) {
        return false;
    }
#endif
    directory = createMcpDirectory();
    if (directory.empty()) {
        return false;
    }
    const auto path = directory / "mcp.sock";
    const auto encoded = path.u8string();
    sockaddr_un address{};
    address.sun_family = AF_UNIX;
    if (encoded.size() >= sizeof(address.sun_path)) {
        std::fprintf(stderr, "[mcp] Socket path exceeds %zu bytes.\n", sizeof(address.sun_path) - 1);
        return false;
    }
    std::memcpy(address.sun_path, encoded.data(), encoded.size());
    listener = socket(AF_UNIX, SOCK_STREAM, 0);
    if (listener == invalid || !configureSocket(listener) ||
        bind(listener, reinterpret_cast<const sockaddr*>(&address), sizeof(address)) != 0) {
        return false;
    }
    endpoint = path;
    if (listen(listener, 4) != 0) {
        return false;
    }
    std::fprintf(stderr, "[mcp] Listening on %s\n", address.sun_path);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[mcp] %s\n", failure.what());
    return false;
}

void McpSocket::disconnect() noexcept {
    if (connected()) {
        closeSocket(client);
        client = invalid;
    }
}

void McpSocket::acceptConnection() noexcept {
    const auto incoming = accept(listener, nullptr, nullptr);
    if (incoming == invalid) {
        return;
    }
    if (connected() || !configureSocket(incoming)) {
        closeSocket(incoming);
        return;
    }
#ifndef _WIN32
    uid_t owner{};
    gid_t group{};
    if (getpeereid(incoming, &owner, &group) != 0 || owner != geteuid()) {
        closeSocket(incoming);
        return;
    }
#endif
    client = incoming;
}

int McpSocket::receive(std::span<char> bytes) const noexcept {
    return transferCount(static_cast<int>(recv(client, bytes.data(), static_cast<int>(bytes.size()), 0)));
}

int McpSocket::send(std::string_view bytes) const noexcept {
    // Limit a large image response to bounded writes per wake.
    const auto count = static_cast<int>(std::min<std::size_t>(bytes.size(), 256 * 1024));
    return transferCount(static_cast<int>(::send(client, bytes.data(), count, 0)));
}
} // namespace derivean::application
