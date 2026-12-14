#include "planet-file/service/NativePlanetFile.hpp"

#if defined(_WIN32)

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <Windows.h>

#include <atomic>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <system_error>
#include <utility>

namespace derivean::engine::planetFile {
namespace {
std::atomic<std::uint64_t> nextTemporaryFile{0};
constexpr int maximumTemporaryAttempts = 64;

std::unexpected<std::string> failure(std::string operation, DWORD error) {
    return std::unexpected(std::move(operation) + ": " +
                           std::error_code(static_cast<int>(error), std::system_category()).message());
}
} // namespace

NativePlanetFile::NativePlanetFile(NativePlanetFileHandle handle,
                                   std::filesystem::path::string_type temporaryName) noexcept
    : handle_(handle), temporaryName_(std::move(temporaryName)) {
}

NativePlanetFile::NativePlanetFile(NativePlanetFile&& other) noexcept
    : handle_(std::exchange(other.handle_, INVALID_HANDLE_VALUE)),
      temporaryName_(std::exchange(other.temporaryName_, {})) {
}

NativePlanetFile::~NativePlanetFile() {
    if (handle_ != INVALID_HANDLE_VALUE) {
        ::CloseHandle(handle_);
    }
    if (!temporaryName_.empty()) {
        ::DeleteFileW(temporaryName_.c_str());
    }
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::openForReading(const std::filesystem::path& path) {
    const auto handle = ::CreateFileW(path.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_DELETE, nullptr,
                                      OPEN_EXISTING, FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
    if (handle == INVALID_HANDLE_VALUE) {
        return failure("Unable to open the planet file", ::GetLastError());
    }
    return NativePlanetFile(handle);
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::lockForWriting(const std::filesystem::path& path) {
    auto lockPath = path;
    lockPath += L".write-lock";
    const auto handle = ::CreateFileW(lockPath.c_str(), GENERIC_READ | GENERIC_WRITE, 0, nullptr, OPEN_ALWAYS,
                                      FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
    if (handle == INVALID_HANDLE_VALUE) {
        return failure("Unable to acquire the planet file writer lock", ::GetLastError());
    }
    NativePlanetFile lock(handle);
    const auto lockSize = lock.size();
    if (!lockSize) {
        return std::unexpected(lockSize.error());
    }
    return lock;
}

std::expected<NativePlanetFile, std::string> NativePlanetFile::createTemporary(const std::filesystem::path& directory) {
    const auto prefix = L".derivean-planet-write." + std::to_wstring(::GetCurrentProcessId()) + L"-";
    for (int attempt = 0; attempt < maximumTemporaryAttempts; ++attempt) {
        const auto serial = nextTemporaryFile.fetch_add(1, std::memory_order_relaxed);
        auto name = (directory / (prefix + std::to_wstring(serial))).native();
        const auto handle =
            ::CreateFileW(name.c_str(), GENERIC_WRITE | DELETE, 0, nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (handle != INVALID_HANDLE_VALUE) {
            return NativePlanetFile(handle, std::move(name));
        }
        const auto error = ::GetLastError();
        if (error != ERROR_FILE_EXISTS && error != ERROR_ALREADY_EXISTS) {
            return failure("Unable to create the temporary planet file", error);
        }
    }
    return std::unexpected("Unable to reserve a unique temporary planet file");
}

std::expected<std::uintmax_t, std::string> NativePlanetFile::size() const {
    if (::GetFileType(handle_) != FILE_TYPE_DISK) {
        return std::unexpected("Planet file must be a regular file");
    }
    BY_HANDLE_FILE_INFORMATION information{};
    if (!::GetFileInformationByHandle(handle_, &information)) {
        return failure("Unable to examine the planet file", ::GetLastError());
    }
    if (information.dwFileAttributes & (FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_REPARSE_POINT)) {
        return std::unexpected("Planet file must be a regular file");
    }
    LARGE_INTEGER size{};
    if (!::GetFileSizeEx(handle_, &size)) {
        return failure("Unable to measure the planet file", ::GetLastError());
    }
    return static_cast<std::uintmax_t>(size.QuadPart);
}

std::expected<std::size_t, std::string> NativePlanetFile::read(std::span<std::byte> bytes) const {
    DWORD count = 0;
    if (!::ReadFile(handle_, bytes.data(), static_cast<DWORD>(bytes.size()), &count, nullptr)) {
        const auto error = ::GetLastError();
        if (error == ERROR_HANDLE_EOF) {
            return 0;
        }
        return failure("Unable to read the planet file", error);
    }
    return count;
}

std::expected<std::size_t, std::string> NativePlanetFile::write(std::span<const std::byte> bytes) const {
    DWORD count = 0;
    if (!::WriteFile(handle_, bytes.data(), static_cast<DWORD>(bytes.size()), &count, nullptr)) {
        return failure("Unable to write the temporary planet file", ::GetLastError());
    }
    return count;
}

std::expected<void, std::string> NativePlanetFile::publish(const std::filesystem::path& destination) {
    std::error_code error;
    const auto target = std::filesystem::absolute(destination, error).make_preferred();
    if (error) {
        return std::unexpected("Unable to resolve the planet file destination: " + error.message());
    }
    const auto& name = target.native();
    if (name.size() > (std::numeric_limits<DWORD>::max() - sizeof(FILE_RENAME_INFO)) / sizeof(wchar_t)) {
        return std::unexpected("Planet file destination is too long");
    }
    const auto nameBytes = name.size() * sizeof(wchar_t);
    const auto bufferSize = sizeof(FILE_RENAME_INFO) + nameBytes;
    const auto buffer = std::make_unique_for_overwrite<std::byte[]>(bufferSize);
    auto* information = new (buffer.get()) FILE_RENAME_INFO{};
    information->ReplaceIfExists = TRUE;
    information->FileNameLength = static_cast<DWORD>(nameBytes);
    std::memcpy(buffer.get() + offsetof(FILE_RENAME_INFO, FileName), name.c_str(), nameBytes + sizeof(wchar_t));
    if (!::FlushFileBuffers(handle_)) {
        return failure("Unable to flush the temporary planet file", ::GetLastError());
    }
    if (!::SetFileInformationByHandle(handle_, FileRenameInfo, information, static_cast<DWORD>(bufferSize))) {
        return failure("Unable to replace the planet file", ::GetLastError());
    }
    temporaryName_.clear();
    return {};
}

} // namespace derivean::engine::planetFile

#endif
