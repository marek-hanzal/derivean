#include "local-socket/service/LocalSocketServer.hpp"

#include "local-socket/fn/CreateLocalSocketDirectory.hpp"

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

namespace derivean::render::localSocket {
namespace {

#ifdef _WIN32
bool configureSocketHandle(SOCKET handle) {
    u_long nonBlockingEnabled = 1;
    return ioctlsocket(handle, FIONBIO, &nonBlockingEnabled) == 0;
}

void closeSocketHandle(SOCKET handle) {
    closesocket(handle);
}

bool shouldRetryLater() {
    const int errorCode = WSAGetLastError();
    return errorCode == WSAEWOULDBLOCK || errorCode == WSAEINTR;
}
#else
bool configureSocketHandle(int handle) {
    const int enabledFlag = 1;
    return fcntl(handle, F_SETFD, FD_CLOEXEC) == 0 && fcntl(handle, F_SETFL, O_NONBLOCK) == 0 &&
           setsockopt(handle, SOL_SOCKET, SO_NOSIGPIPE, &enabledFlag, sizeof(enabledFlag)) == 0;
}

void closeSocketHandle(int handle) {
    close(handle);
}

bool shouldRetryLater() {
    return errno == EAGAIN || errno == EWOULDBLOCK || errno == EINTR;
}
#endif

int normalizeReceiveCount(int transferredBytes) {
    if (transferredBytes > 0) {
        return transferredBytes;
    }
    if (transferredBytes == 0) {
        return -1;
    }
    return shouldRetryLater() ? 0 : -2;
}

int normalizeSendCount(int transferredBytes) {
    if (transferredBytes < 0 && shouldRetryLater()) {
        return 0;
    }
    return transferredBytes > 0 ? transferredBytes : -1;
}

} // namespace

LocalSocketServer::~LocalSocketServer() {
    disconnect();
    if (listenerHandle_ != invalidHandle) {
        closeSocketHandle(listenerHandle_);
    }
    std::error_code filesystemError;
    if (!endpointPath_.empty()) {
        std::filesystem::remove(endpointPath_, filesystemError);
    }
    if (!directoryPath_.empty() && !std::filesystem::remove(directoryPath_, filesystemError) && filesystemError) {
        std::fprintf(stderr, "[mcp] Endpoint cleanup failed (%d).\n", filesystemError.value());
    }
#ifdef _WIN32
    if (winsockStarted_) {
        WSACleanup();
    }
#endif
}

bool LocalSocketServer::open() try {
#ifdef _WIN32
    WSADATA winsockData{};
    winsockStarted_ = WSAStartup(MAKEWORD(2, 2), &winsockData) == 0;
    if (!winsockStarted_) {
        return false;
    }
#endif
    directoryPath_ = createLocalSocketDirectory();
    if (directoryPath_.empty()) {
        return false;
    }
    const auto socketPath = directoryPath_ / "mcp.sock";
    const auto encodedPath = socketPath.u8string();
    sockaddr_un socketAddress{};
    socketAddress.sun_family = AF_UNIX;
    if (encodedPath.size() >= sizeof(socketAddress.sun_path)) {
        std::fprintf(stderr, "[mcp] Socket path exceeds %zu bytes.\n", sizeof(socketAddress.sun_path) - 1U);
        return false;
    }
    std::memcpy(socketAddress.sun_path, encodedPath.data(), encodedPath.size());
    listenerHandle_ = socket(AF_UNIX, SOCK_STREAM, 0);
    if (listenerHandle_ == invalidHandle || !configureSocketHandle(listenerHandle_) ||
        bind(listenerHandle_, reinterpret_cast<const sockaddr*>(&socketAddress), sizeof(socketAddress)) != 0) {
        return false;
    }
    endpointPath_ = socketPath;
    if (listen(listenerHandle_, 4) != 0) {
        return false;
    }
    std::fprintf(stderr, "[mcp] Listening on %s\n", socketAddress.sun_path);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[mcp] %s\n", failure.what());
    return false;
}

void LocalSocketServer::disconnect() noexcept {
    if (connected()) {
        closeSocketHandle(clientHandle_);
        clientHandle_ = invalidHandle;
    }
}

void LocalSocketServer::acceptConnection() noexcept {
    const auto incomingHandle = accept(listenerHandle_, nullptr, nullptr);
    if (incomingHandle == invalidHandle) {
        return;
    }
    if (connected() || !configureSocketHandle(incomingHandle)) {
        closeSocketHandle(incomingHandle);
        return;
    }
#ifndef _WIN32
    uid_t peerOwner{};
    gid_t peerGroup{};
    if (getpeereid(incomingHandle, &peerOwner, &peerGroup) != 0 || peerOwner != geteuid()) {
        closeSocketHandle(incomingHandle);
        return;
    }
#endif
    clientHandle_ = incomingHandle;
}

int LocalSocketServer::receive(std::span<char> destinationBytes) const noexcept {
    return normalizeReceiveCount(
        static_cast<int>(recv(clientHandle_, destinationBytes.data(), static_cast<int>(destinationBytes.size()), 0)));
}

int LocalSocketServer::send(std::string_view sourceBytes) const noexcept {
    // Limit a large response to bounded writes per wake.
    const auto writeCount = static_cast<int>(std::min<std::size_t>(sourceBytes.size(), 256U * 1024U));
    return normalizeSendCount(static_cast<int>(::send(clientHandle_, sourceBytes.data(), writeCount, 0)));
}

} // namespace derivean::render::localSocket
