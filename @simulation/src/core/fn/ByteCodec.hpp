#pragma once

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core {

// IEEE 802.3 CRC-32 checksum over an arbitrary byte span.
uint32_t crc32Bytes(std::span<const uint8_t> data);

// Deterministic, dependency-free LZ-block lossless compression for checkpoint storage.
std::vector<uint8_t> compressBlock(std::span<const uint8_t> raw);

// Decompresses a block produced by `compressBlock` into an expected uncompressed byte size.
// Returns std::nullopt if the stream is truncated, malformed, or exceeds `expectedSize`.
std::optional<std::vector<uint8_t>> decompressBlock(std::span<const uint8_t> compressed, size_t expectedSize);

} // namespace derivean::core
