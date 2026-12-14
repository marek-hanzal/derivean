#include "planet-file/service/NativePlanetFile.hpp"

#if !defined(_WIN32)

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <system_error>
#include <unistd.h>
#include <utility>

namespace derivean::engine::planetFile {
namespace {
constexpr int invalidHandle = -1;

std::unexpected<std::string> failure(std::string operation, int error) {
    return std::unexpected(std::move(operation) + ": " + std::error_code(error, std::generic_category()).message());
}
} // namespace

NativePlanetFile::NativePlanetFile(NativePlanetFileHandle handle,
                                   std::filesystem::path::string_type temporaryName) noexcept
    : handle_(handle), temporaryName_(std::move(temporaryName)) {
}

NativePlanetFile::NativePlanetFile(NativePlanetFile&& other) noexcept
    : handle_(std::exchange(other.handle_, invalidHandle)), temporaryName_(std::exchange(other.temporaryName_, {})) {
}

NativePlanetFile::~NativePlanetFile() {
    if (handle_ != invalidHandle) {
        ::close(handle_);
    }
    if (!temporaryName_.empty()) {
        ::unlink(temporaryName_.c_str());
    }
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::openForReading(const std::filesystem::path& path) {
    const auto handle = ::open(path.c_str(), O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK);
    if (handle == invalidHandle) {
        return failure("Unable to open the planet file", errno);
    }
    return NativePlanetFile(handle);
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::lockForWriting(const std::filesystem::path& path) {
    auto lockPath = path;
    lockPath += ".write-lock";
    const auto handle = ::open(lockPath.c_str(), O_RDWR | O_CREAT | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK, 0600);
    if (handle == invalidHandle) {
        return failure("Unable to open the planet file writer lock", errno);
    }
    NativePlanetFile lock(handle);
    const auto lockSize = lock.size();
    if (!lockSize) {
        return std::unexpected(lockSize.error());
    }
    if (::flock(handle, LOCK_EX | LOCK_NB) != 0) {
        return failure("Unable to acquire the planet file writer lock", errno);
    }
    return lock;
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::createTemporary(const std::filesystem::path& directory) {
    auto name = (directory / ".derivean-planet-write.XXXXXX").native();
    const auto handle = ::mkostemp(name.data(), O_CLOEXEC);
    if (handle == invalidHandle) {
        return failure("Unable to create the temporary planet file", errno);
    }
    return NativePlanetFile(handle, std::move(name));
}

std::expected<std::uintmax_t, std::string> NativePlanetFile::size() const {
    struct stat status{};
    if (::fstat(handle_, &status) != 0) {
        return failure("Unable to measure the planet file", errno);
    }
    if (!S_ISREG(status.st_mode) || status.st_size < 0) {
        return std::unexpected("Planet file must be a regular file");
    }
    return static_cast<std::uintmax_t>(status.st_size);
}

std::expected<std::size_t, std::string> NativePlanetFile::read(std::span<std::byte> bytes) const {
    ssize_t count;
    do {
        count = ::read(handle_, bytes.data(), bytes.size());
    } while (count < 0 && errno == EINTR);
    if (count < 0) {
        return failure("Unable to read the planet file", errno);
    }
    return static_cast<std::size_t>(count);
}

std::expected<std::size_t, std::string> NativePlanetFile::write(std::span<const std::byte> bytes) const {
    ssize_t count;
    do {
        count = ::write(handle_, bytes.data(), bytes.size());
    } while (count < 0 && errno == EINTR);
    if (count < 0) {
        return failure("Unable to write the temporary planet file", errno);
    }
    return static_cast<std::size_t>(count);
}

std::expected<void, std::string> NativePlanetFile::publish(const std::filesystem::path& destination) {
    int result;
    do {
        result = ::fsync(handle_);
    } while (result != 0 && errno == EINTR);
    if (result != 0) {
        return failure("Unable to flush the temporary planet file", errno);
    }
    if (::close(std::exchange(handle_, invalidHandle)) != 0) {
        return failure("Unable to close the temporary planet file", errno);
    }
    if (::rename(temporaryName_.c_str(), destination.c_str()) != 0) {
        return failure("Unable to replace the planet file", errno);
    }
    temporaryName_.clear();
    return {};
}

} // namespace derivean::engine::planetFile

#endif
