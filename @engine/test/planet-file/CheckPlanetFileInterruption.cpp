#include "planet-file/fn/PlanetFile.hpp"

#include <algorithm>
#include <cstdio>
#include <span>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <Windows.h>
#else
#include <cerrno>
#include <csignal>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace derivean::engine::test {
namespace {
using planetFile::readPlanetFile;
using planetFile::writePlanetFileAtomically;

bool require(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "Planet file interruption | %s\n", message);
    }
    return condition;
}

#if !defined(_WIN32)
constexpr std::size_t limitedFileBytes = 512;

void stopOnFileSizeLimit(int) {
    ::kill(::getpid(), SIGSTOP);
}

pid_t launchLimitedWriter(const std::filesystem::path& path, std::span<const std::byte> replacement, bool interrupt) {
    const auto child = ::fork();
    if (child != 0) {
        return child;
    }
    const struct rlimit limit{limitedFileBytes, limitedFileBytes};
    struct sigaction action{};
    action.sa_handler = interrupt ? stopOnFileSizeLimit : SIG_IGN;
    static_cast<void>(sigemptyset(&action.sa_mask));
    if (::sigaction(SIGXFSZ, &action, nullptr) != 0 || ::setrlimit(RLIMIT_FSIZE, &limit) != 0) {
        ::_exit(2);
    }
    ::_exit(writePlanetFileAtomically(path, replacement) ? 1 : 0);
}

bool waitForChild(pid_t child, int& status, int flags) {
    pid_t observed;
    do {
        observed = ::waitpid(child, &status, flags);
    } while (observed < 0 && errno == EINTR);
    return observed == child;
}

std::size_t countPartialFiles(const std::filesystem::path& directory, const std::vector<std::byte>& replacement) {
    std::size_t partialFiles = 0;
    for (const auto& entry : std::filesystem::directory_iterator(directory)) {
        if (entry.path().filename().string().starts_with(".derivean-planet-write.")) {
            const auto part = readPlanetFile(entry.path(), limitedFileBytes);
            if (part && part->size() == limitedFileBytes &&
                std::ranges::equal(*part, std::span(replacement).first(limitedFileBytes))) {
                ++partialFiles;
            }
        }
    }
    return partialFiles;
}

bool checkStoppedWriter(const std::filesystem::path& path, const std::vector<std::byte>& original,
                        const std::vector<std::byte>& replacement) {
    const auto child = launchLimitedWriter(path, replacement, true);
    if (!require(child > 0, "could not start the writer process")) {
        return false;
    }
    int status = 0;
    if (!require(waitForChild(child, status, WUNTRACED) && WIFSTOPPED(status),
                 "writer should stop after a partial write")) {
        return false;
    }
    // Kill and reap the stopped writer even if the assertions below fail.
    bool passed = false;
    try {
        passed =
            require(WSTOPSIG(status) == SIGSTOP, "the file-size limit should stop the writer") &&
            require(countPartialFiles(path.parent_path(), replacement) == 1,
                    "one partial file should contain the first 512 bytes") &&
            require(!writePlanetFileAtomically(path, replacement),
                    "a different process should be excluded from this slot") &&
            require(writePlanetFileAtomically(path.parent_path() / "independent.drvplanet", replacement).has_value(),
                    "the lock should leave another slot writable") &&
            require(readPlanetFile(path, original.size()) == original,
                    "the published file should still contain the original bytes");
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Planet file interruption | %s\n", failure.what());
    }
    const bool terminated = ::kill(child, SIGKILL) == 0 && waitForChild(child, status, 0) && WIFSIGNALED(status) &&
                            WTERMSIG(status) == SIGKILL;
    return require(terminated, "paused writer should be killed without cleanup") && passed;
}
#endif
} // namespace

bool checkPlanetWriteInterruption(const std::filesystem::path& directory) {
    const auto path = directory / "interruption.drvplanet";
    const std::vector original{std::byte{0x12}, std::byte{0x34}};
    const std::vector<std::byte> replacement(8192, std::byte{0x56});
    if (!require(writePlanetFileAtomically(path, original).has_value(), "original slot should be writable")) {
        return false;
    }
#if defined(_WIN32)
    auto lockPath = path;
    lockPath += L".write-lock";
    const auto lock =
        ::CreateFileW(lockPath.c_str(), GENERIC_READ, 0, nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (!require(lock != INVALID_HANDLE_VALUE, "test should acquire the writer lock")) {
        return false;
    }
    const bool locked = !writePlanetFileAtomically(path, replacement);
    ::CloseHandle(lock);
    if (!require(locked, "a competing writer should fail while the lock is held")) {
        return false;
    }
    const auto openDestination = ::CreateFileW(path.c_str(), GENERIC_READ, FILE_SHARE_READ, nullptr, OPEN_EXISTING,
                                               FILE_ATTRIBUTE_NORMAL, nullptr);
    if (!require(openDestination != INVALID_HANDLE_VALUE, "test should be able to forbid deleting the destination")) {
        return false;
    }
    const bool blocked = !writePlanetFileAtomically(path, replacement);
    ::CloseHandle(openDestination);
    if (!require(blocked, "rename should fail while the existing file denies delete sharing")) {
        return false;
    }
#else
    const auto failedChild = launchLimitedWriter(path, replacement, false);
    int status = 0;
    if (!require(failedChild > 0 && waitForChild(failedChild, status, 0) && WIFEXITED(status) &&
                     WEXITSTATUS(status) == 0,
                 "a resource-limited writer should return a write error") ||
        !require(countPartialFiles(directory, replacement) == 0,
                 "a returned write error should remove the partial file") ||
        !checkStoppedWriter(path, original, replacement) ||
        !require(countPartialFiles(directory, replacement) == 1,
                 "an abrupt shutdown should leave only the unpublished partial file")) {
        return false;
    }
    const auto namedPipe = directory / "nonregular";
    if (!require(::mkfifo(namedPipe.c_str(), 0600) == 0 && !readPlanetFile(namedPipe, original.size()),
                 "opening a special file should fail without blocking")) {
        return false;
    }
#endif
    return require(readPlanetFile(path, original.size()) == original,
                   "the previous file should survive failed or interrupted writes") &&
           require(writePlanetFileAtomically(path, replacement).has_value(),
                   "a later write should acquire the released lock") &&
           require(readPlanetFile(path, replacement.size()) == replacement,
                   "a later write should publish only complete bytes");
}

} // namespace derivean::engine::test
