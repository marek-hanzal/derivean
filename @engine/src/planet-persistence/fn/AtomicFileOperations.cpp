#include "planet-persistence/fn/AtomicFileOperations.hpp"

#include <atomic>
#include <cerrno>
#include <cstring>
#include <format>
#include <system_error>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <io.h>
#include <windows.h>
#else
#include <unistd.h>
#endif

namespace derivean::engine::planetPersistence {
namespace {

std::atomic<std::uint64_t> temporaryFileCounter{0U};

struct FileStreamCloser {
    void operator()(std::FILE* handle) const noexcept {
        if (handle != nullptr) {
            std::fclose(handle);
        }
    }
};

using UniqueFileHandle = std::unique_ptr<std::FILE, FileStreamCloser>;

[[nodiscard]] UniqueFileHandle openBinaryFile(const std::filesystem::path& filePath, const char* mode) noexcept {
#ifdef _WIN32
    std::FILE* rawHandle = nullptr;
    const std::wstring wideMode(mode, mode + std::strlen(mode));
    if (_wfopen_s(&rawHandle, filePath.c_str(), wideMode.c_str()) != 0) {
        return nullptr;
    }
    return UniqueFileHandle{rawHandle};
#else
    return UniqueFileHandle{std::fopen(filePath.c_str(), mode)};
#endif
}

[[nodiscard]] bool seekFile64(std::FILE* fileHandle, std::uint64_t offsetBytes) noexcept {
#ifdef _WIN32
    return _fseeki64(fileHandle, static_cast<std::int64_t>(offsetBytes), SEEK_SET) == 0;
#else
    return fseeko(fileHandle, static_cast<off_t>(offsetBytes), SEEK_SET) == 0;
#endif
}

} // namespace

std::filesystem::path createSiblingTemporaryFilePath(const std::filesystem::path& targetPath) {
    const std::uint64_t sequence = temporaryFileCounter.fetch_add(1U, std::memory_order_relaxed) + 1U;
#ifdef _WIN32
    const auto processIdentifier = static_cast<std::uint64_t>(GetCurrentProcessId());
#else
    const auto processIdentifier = static_cast<std::uint64_t>(getpid());
#endif
    std::filesystem::path temporaryPath = targetPath;
    temporaryPath += std::format(".part.{}.{}", processIdentifier, sequence);
    return temporaryPath;
}

std::expected<void, std::string> flushFileStreamToStorage(std::FILE* fileHandle) {
    if (fileHandle == nullptr) {
        return std::unexpected("Cannot flush null file stream");
    }
    if (std::fflush(fileHandle) != 0) {
        return std::unexpected(std::format("Failed to flush archive stream: {}", std::strerror(errno)));
    }
#ifdef _WIN32
    const int descriptor = _fileno(fileHandle);
    const HANDLE nativeHandle = reinterpret_cast<HANDLE>(_get_osfhandle(descriptor));
    if (nativeHandle == INVALID_HANDLE_VALUE || FlushFileBuffers(nativeHandle) == 0) {
        return std::unexpected("Failed to commit archive buffers to disk");
    }
#else
    const int descriptor = fileno(fileHandle);
    if (descriptor < 0 || fsync(descriptor) != 0) {
        return std::unexpected(std::format("Failed to synchronize archive file to disk: {}", std::strerror(errno)));
    }
#endif
    return {};
}

std::expected<void, std::string> replaceFileAtomically(const std::filesystem::path& temporaryPath,
                                                       const std::filesystem::path& destinationPath) {
#ifdef _WIN32
    if (MoveFileExW(temporaryPath.c_str(), destinationPath.c_str(),
                    MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) == 0) {
        return std::unexpected("Failed to atomically replace destination archive file");
    }
#else
    std::error_code renameError;
    std::filesystem::rename(temporaryPath, destinationPath, renameError);
    if (renameError) {
        return std::unexpected(std::format("Failed to atomically commit archive '{}': {}", destinationPath.string(),
                                           renameError.message()));
    }
#endif
    return {};
}

std::expected<void, std::string> writeFileAtomically(const std::filesystem::path& destinationPath,
                                                     std::span<const std::uint8_t> bytes,
                                                     FileDurabilityMode durabilityMode) {
    const std::filesystem::path parentDirectory = destinationPath.parent_path();
    if (!parentDirectory.empty()) {
        std::error_code directoryError;
        std::filesystem::create_directories(parentDirectory, directoryError);
        if (directoryError) {
            return std::unexpected(std::format("Failed to create archive directory '{}': {}", parentDirectory.string(),
                                               directoryError.message()));
        }
    }
    const std::filesystem::path temporaryPath = createSiblingTemporaryFilePath(destinationPath);
    auto cleanupTemporary = [&]() noexcept {
        std::error_code removeError;
        std::filesystem::remove(temporaryPath, removeError);
    };

    {
        auto fileHandle = openBinaryFile(temporaryPath, "wb");
        if (!fileHandle) {
            return std::unexpected(
                std::format("Failed to open temporary file '{}' for writing", temporaryPath.string()));
        }
        if (!bytes.empty() && std::fwrite(bytes.data(), 1U, bytes.size(), fileHandle.get()) != bytes.size()) {
            fileHandle.reset();
            cleanupTemporary();
            return std::unexpected(std::format("Failed to write bytes to '{}'", temporaryPath.string()));
        }
        if (durabilityMode == FileDurabilityMode::SynchronizedToStorage) {
            if (auto flushed = flushFileStreamToStorage(fileHandle.get()); !flushed) {
                fileHandle.reset();
                cleanupTemporary();
                return flushed;
            }
        } else if (std::fflush(fileHandle.get()) != 0) {
            fileHandle.reset();
            cleanupTemporary();
            return std::unexpected(std::format("Failed to flush archive stream: {}", std::strerror(errno)));
        }
    }

    if (auto replaced = replaceFileAtomically(temporaryPath, destinationPath); !replaced) {
        cleanupTemporary();
        return replaced;
    }
    return {};
}

std::expected<std::vector<std::uint8_t>, std::string> readFileByteRange(const std::filesystem::path& filePath,
                                                                        std::uint64_t offsetBytes,
                                                                        std::uint64_t byteCount) {
    auto fileHandle = openBinaryFile(filePath, "rb");
    if (!fileHandle) {
        return std::unexpected(std::format("Failed to open archive file '{}' for reading", filePath.string()));
    }
    if (!seekFile64(fileHandle.get(), offsetBytes)) {
        return std::unexpected(std::format("Failed to seek to offset {} in '{}'", offsetBytes, filePath.string()));
    }
    std::vector<std::uint8_t> bytes(static_cast<std::size_t>(byteCount));
    if (byteCount > 0U && std::fread(bytes.data(), 1U, bytes.size(), fileHandle.get()) != bytes.size()) {
        return std::unexpected(std::format("Unexpected end of file while reading '{}'", filePath.string()));
    }
    return bytes;
}

std::expected<std::vector<std::uint8_t>, std::string> readEntireFileBounded(const std::filesystem::path& filePath,
                                                                            std::uint64_t maximumByteSize) {
    std::error_code sizeError;
    const std::uint64_t fileSizeBytes = std::filesystem::file_size(filePath, sizeError);
    if (sizeError) {
        return std::unexpected(std::format("Failed to inspect file '{}': {}", filePath.string(), sizeError.message()));
    }
    if (fileSizeBytes > maximumByteSize) {
        return std::unexpected(std::format("File '{}' exceeds maximum allowed size", filePath.string()));
    }
    return readFileByteRange(filePath, 0U, fileSizeBytes);
}

} // namespace derivean::engine::planetPersistence
