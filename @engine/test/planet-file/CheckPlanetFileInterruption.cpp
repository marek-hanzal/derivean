#include "planet-file/fn/PlanetFile.hpp"
#include "planet-file/service/PlanetFileReservation.hpp"

#include <algorithm>
#include <cstdio>
#include <exception>
#include <span>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <Windows.h>
#elif defined(__APPLE__)
#include <array>
#include <cerrno>
#include <csignal>
#include <cstdint>
#include <mach-o/dyld.h>
#include <spawn.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
extern char** environ;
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

#if defined(__APPLE__)
constexpr std::size_t limitedFileBytes = 512;

pid_t launchLimitedWriter(const std::filesystem::path& path) {
    std::uint32_t imageLength = 0;
    _NSGetExecutablePath(nullptr, &imageLength);
    std::vector<char> imagePath(imageLength);
    if (_NSGetExecutablePath(imagePath.data(), &imageLength) != 0) {
        return -1;
    }
    auto executable = (std::filesystem::path(imagePath.data()).parent_path() / "derivean-planet-file-writer").native();
    auto destination = path.native();
    std::array arguments{executable.data(), destination.data(), static_cast<char*>(nullptr)};
    pid_t child = 0;
    const auto error = ::posix_spawn(&child, executable.c_str(), nullptr, nullptr, arguments.data(), environ);
    if (error != 0) {
        std::fprintf(stderr, "Planet file interruption | posix_spawn: %s (%d)\n", executable.c_str(), error);
        return -1;
    }
    return child;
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

bool checkReservedWriter(const std::filesystem::path& path) {
    const auto reservation = planetFile::reservePlanetFile(path);
    if (!require(reservation.has_value(), "first process should reserve the slot before encoding")) {
        return false;
    }
    const auto child = launchLimitedWriter(path);
    int status = 0;
    if (!require(child > 0 && waitForChild(child, status, WUNTRACED), "could not collect the competing writer")) {
        return false;
    }
    if (WIFSTOPPED(status)) {
        ::kill(child, SIGKILL);
        waitForChild(child, status, 0);
        return require(false, "competing process reached a partial write in the reserved slot");
    }
    return require(WIFEXITED(status) && WEXITSTATUS(status) == 0, "competing process should return a write error");
}

bool checkStoppedWriter(const std::filesystem::path& path, const std::vector<std::byte>& original,
                        const std::vector<std::byte>& replacement, bool interrupt) {
    const auto child = launchLimitedWriter(path);
    if (!require(child > 0, "could not start the writer process")) {
        return false;
    }
    int status = 0;
    if (!require(waitForChild(child, status, WUNTRACED) && WIFSTOPPED(status),
                 "writer should stop after a partial write")) {
        return false;
    }
    // Reap the stopped writer even if the assertions below fail.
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
    const int terminationSignal = interrupt ? SIGKILL : SIGCONT;
    if (!require(::kill(child, terminationSignal) == 0 && waitForChild(child, status, WUNTRACED),
                 "could not collect the limited writer")) {
        return false;
    }
    if (WIFSTOPPED(status)) {
        ::kill(child, SIGKILL);
        waitForChild(child, status, 0);
        return require(false, "resumed writer stopped again");
    }
    const bool terminated =
        interrupt ? WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL : WIFEXITED(status) && WEXITSTATUS(status) == 0;
    return require(terminated, "writer should be killed or report its write error as requested") && passed;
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
#elif defined(__APPLE__)
    if (!checkReservedWriter(path) || !checkStoppedWriter(path, original, replacement, false) ||
        !require(countPartialFiles(directory, replacement) == 0,
                 "a returned write error should remove the partial file") ||
        !checkStoppedWriter(path, original, replacement, true) ||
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
