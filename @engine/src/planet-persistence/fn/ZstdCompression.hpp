#pragma once

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

struct ZSTD_CDict_s;
struct ZSTD_DDict_s;

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// Compresses an uncompressed payload buffer with Zstandard (parallel multi-frame chunking for large payloads
// with built-in xxHash content checksums on every frame, optionally reusing a pre-digested `ZSTD_CDict`).
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> compressArchivePayload(
    std::span<const std::uint8_t> uncompressedBytes, int compressionLevel, core::WorkQueue* workQueue = nullptr,
    const ZSTD_CDict_s* compressionDictionary = nullptr);

// Decompresses a single-frame or multi-frame Zstandard payload into a buffer of exact expected uncompressed size
// using `core::WorkQueue` parallel workers and an optional pre-digested `ZSTD_DDict` when supplied.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> decompressArchivePayload(
    std::span<const std::uint8_t> compressedBytes, std::uint64_t expectedUncompressedSizeBytes,
    core::WorkQueue* workQueue = nullptr, const ZSTD_DDict_s* decompressionDictionary = nullptr);

} // namespace derivean::engine::planetPersistence
