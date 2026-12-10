#include "mcp/service/McpStandardStreams.hpp"

#include <algorithm>
#include <cstdio>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <io.h>
#include <windows.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <poll.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace derivean::application {

#ifdef _WIN32
namespace {

HANDLE nativeHandle(int descriptor) {
    return reinterpret_cast<HANDLE>(_get_osfhandle(descriptor));
}

} // namespace
#endif

McpStandardStreams::~McpStandardStreams() {
    if (outputDescriptor < 0) {
        return;
    }
#ifdef _WIN32
    _close(outputDescriptor);
#else
    close(outputDescriptor);
#endif
}

bool McpStandardStreams::open() {
    if (std::fflush(stdout) != 0) {
        return false;
    }
#ifdef _WIN32
    const auto inputType = GetFileType(nativeHandle(_fileno(stdin)));
    if (inputType != FILE_TYPE_PIPE && inputType != FILE_TYPE_DISK) {
        return false;
    }
    outputDescriptor = _dup(_fileno(stdout));
    if (outputDescriptor < 0) {
        return false;
    }
    const auto output = nativeHandle(outputDescriptor);
    if (!SetHandleInformation(output, HANDLE_FLAG_INHERIT, 0)) {
        return false;
    }
    const auto outputType = GetFileType(output);
    if (outputType == FILE_TYPE_PIPE) {
        DWORD mode = PIPE_NOWAIT;
        if (!SetNamedPipeHandleState(output, &mode, nullptr, nullptr)) {
            return false;
        }
    } else if (outputType != FILE_TYPE_DISK) {
        return false;
    }
    return _dup2(_fileno(stderr), _fileno(stdout)) == 0 &&
           SetStdHandle(STD_OUTPUT_HANDLE, nativeHandle(_fileno(stdout)));
#else
    outputDescriptor = fcntl(STDOUT_FILENO, F_DUPFD_CLOEXEC, 3);
    if (outputDescriptor < 0) {
        return false;
    }
    struct stat inputStatus{}, outputStatus{};
    if (fstat(STDIN_FILENO, &inputStatus) != 0 || fstat(outputDescriptor, &outputStatus) != 0) {
        return false;
    }
    if (!S_ISFIFO(inputStatus.st_mode) && !S_ISSOCK(inputStatus.st_mode) && !S_ISREG(inputStatus.st_mode)) {
        return false;
    }
    if (S_ISFIFO(outputStatus.st_mode) || S_ISSOCK(outputStatus.st_mode)) {
        const int flags = fcntl(outputDescriptor, F_GETFL);
        if (flags < 0 ||
            fcntl(outputDescriptor, F_SETFL,
                  static_cast<int>(static_cast<unsigned>(flags) | static_cast<unsigned>(O_NONBLOCK))) < 0 ||
            fcntl(outputDescriptor, F_SETNOSIGPIPE, 1) < 0) {
            return false;
        }
    } else if (!S_ISREG(outputStatus.st_mode)) {
        return false;
    }
    return dup2(STDERR_FILENO, STDOUT_FILENO) >= 0;
#endif
}

std::ptrdiff_t McpStandardStreams::read(std::span<char> buffer) const {
#ifdef _WIN32
    const auto input = nativeHandle(_fileno(stdin));
    DWORD available = static_cast<DWORD>(buffer.size());
    if (GetFileType(input) == FILE_TYPE_PIPE) {
        if (!PeekNamedPipe(input, nullptr, 0, nullptr, &available, nullptr)) {
            return -1;
        }
        if (available == 0) {
            return 0;
        }
    }
    DWORD received = 0;
    if (!ReadFile(input, buffer.data(), std::min(static_cast<DWORD>(buffer.size()), available), &received, nullptr)) {
        return -1;
    }
    return received == 0 ? -1 : static_cast<std::ptrdiff_t>(received);
#else
    pollfd input{.fd = STDIN_FILENO, .events = POLLIN, .revents = 0};
    const int ready = poll(&input, 1, 0);
    if (ready <= 0) {
        return ready < 0 && errno != EINTR ? -1 : 0;
    }
    const auto received = ::read(STDIN_FILENO, buffer.data(), buffer.size());
    if (received < 0 && (errno == EINTR || errno == EAGAIN || errno == EWOULDBLOCK)) {
        return 0;
    }
    return received <= 0 ? -1 : received;
#endif
}

std::ptrdiff_t McpStandardStreams::write(std::string_view bytes) const {
#ifdef _WIN32
    DWORD sent = 0;
    if (!WriteFile(nativeHandle(outputDescriptor), bytes.data(), static_cast<DWORD>(bytes.size()), &sent, nullptr)) {
        return -1;
    }
    return static_cast<std::ptrdiff_t>(sent);
#else
    const auto sent = ::write(outputDescriptor, bytes.data(), bytes.size());
    if (sent < 0 && (errno == EINTR || errno == EAGAIN || errno == EWOULDBLOCK)) {
        return 0;
    }
    return sent;
#endif
}

bool McpStandardStreams::inputDisconnected() const {
#ifdef _WIN32
    const auto input = nativeHandle(_fileno(stdin));
    return GetFileType(input) == FILE_TYPE_PIPE && !PeekNamedPipe(input, nullptr, 0, nullptr, nullptr, nullptr);
#else
    pollfd input{.fd = STDIN_FILENO, .events = POLLIN, .revents = 0};
    constexpr unsigned disconnectMask =
        static_cast<unsigned>(POLLHUP) | static_cast<unsigned>(POLLERR) | static_cast<unsigned>(POLLNVAL);
    return poll(&input, 1, 0) > 0 && (static_cast<unsigned>(input.revents) & disconnectMask) != 0U;
#endif
}

} // namespace derivean::application
