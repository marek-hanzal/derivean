#pragma once

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// Compresses an uncompressed checkpoint buffer with Zstandard (parallel multi-frame chunking for large payloads
// with built-in xxHash content checksums on every frame).
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> compressArchivePayload(
    std::span<const std::uint8_t> uncompressedBytes, int compressionLevel, core::WorkQueue* workQueue = nullptr);

// Decompresses a single-frame or multi-frame Zstandard payload into a buffer of exact expected uncompressed size
// using core::WorkQueue parallel workers when available.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> decompressArchivePayload(
    std::span<const std::uint8_t> compressedBytes, std::uint64_t expectedUncompressedSizeBytes,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::planetPersistence
