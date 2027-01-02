#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetPersistence {

struct DeltaAutosaveFileHeader {
    std::array<char, 8> formatMagic = deltaAutosaveFormatMagic;
    std::uint32_t formatVersion = deltaAutosaveFormatVersion;
    std::uint32_t headerFlags = 0U;
    std::array<std::uint8_t, 32> planetIdentityHash{};
    std::uint64_t baseCheckpointStep = 0U;
    std::uint64_t baseSnapshotRevision = 0U;
    std::uint64_t latestGeneration = 0U;
    std::uint32_t recordCount = 0U;
    std::uint32_t dictionaryIdentifier = 0U;
    std::uint64_t dictionaryChecksum = 0U;
};

struct DeltaAutosaveRecordHeader {
    std::array<char, 4> recordMagic = deltaAutosaveRecordMagic;
    std::uint32_t recordFlags = 0U;
    std::uint64_t deltaGeneration = 0U;
    std::uint64_t compressedPayloadSizeBytes = 0U;
    std::uint64_t uncompressedPayloadSizeBytes = 0U;
    std::uint64_t compressedPayloadChecksum = 0U;
};

// Encodes and CRC-32 seals the 96-byte `.drvdelta` file header.
[[nodiscard]] std::array<std::uint8_t, deltaAutosaveFileHeaderByteSize> encodeDeltaAutosaveFileHeader(
    const DeltaAutosaveFileHeader& header);

// Validates magic, format version, CRC-32 checksum, and record count bounds on a 96-byte `.drvdelta` header.
[[nodiscard]] std::expected<DeltaAutosaveFileHeader, std::string> decodeAndValidateDeltaAutosaveFileHeader(
    std::span<const std::uint8_t> headerBytes);

// Encodes and CRC-32 seals a 48-byte `.drvdelta` frame record header.
[[nodiscard]] std::array<std::uint8_t, deltaAutosaveRecordHeaderByteSize> encodeDeltaAutosaveRecordHeader(
    const DeltaAutosaveRecordHeader& header);

// Validates magic, CRC-32 checksum, and size limits on a 48-byte `.drvdelta` frame record header.
[[nodiscard]] std::expected<DeltaAutosaveRecordHeader, std::string> decodeAndValidateDeltaAutosaveRecordHeader(
    std::span<const std::uint8_t> recordHeaderBytes);

} // namespace derivean::engine::planetPersistence
