#pragma once

#include <cstdint>
#include <cstdio>
#include <expected>
#include <filesystem>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

enum class FileDurabilityMode : std::uint8_t {
    SynchronizedToStorage = 0U,
    AtomicRenameBuffered = 1U,
};

// Creates a unique sibling temporary path in the same directory as targetPath for atomic replacement.
[[nodiscard]] std::filesystem::path createSiblingTemporaryFilePath(const std::filesystem::path& targetPath);

// Flushes stdio buffers and commits kernel file buffers to durable storage before closing.
[[nodiscard]] std::expected<void, std::string> flushFileStreamToStorage(std::FILE* fileHandle);

// Replaces destinationPath with temporaryPath atomically within the same volume/directory.
[[nodiscard]] std::expected<void, std::string> replaceFileAtomically(const std::filesystem::path& temporaryPath,
                                                                     const std::filesystem::path& destinationPath);

// Writes an entire buffer atomically via sibling temp file + flush + atomic rename.
[[nodiscard]] std::expected<void, std::string> writeFileAtomically(
    const std::filesystem::path& destinationPath, std::span<const std::uint8_t> bytes,
    FileDurabilityMode durabilityMode = FileDurabilityMode::SynchronizedToStorage);

// Reads an exact byte slice at offsetBytes from filePath using O(1) random seek.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> readFileByteRange(
    const std::filesystem::path& filePath, std::uint64_t offsetBytes, std::uint64_t byteCount);

// Reads an entire file into memory up to maximumByteSize.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> readEntireFileBounded(
    const std::filesystem::path& filePath, std::uint64_t maximumByteSize);

} // namespace derivean::engine::planetPersistence
