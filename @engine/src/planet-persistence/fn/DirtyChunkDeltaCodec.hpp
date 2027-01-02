#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/fn/DeltaAutosaveHeaders.hpp"
#include "planet-persistence/schema/DirtyChunkDeltaAutosaveTypes.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

struct EncodedDeltaAutosaveRecord {
    DeltaAutosaveRecordHeader header{};
    std::vector<std::uint8_t> serializedRecordBytes{};
    bool usedSurfaceDictionary = false;
};

// Serializes a single dirty-chunk delta frame into a deterministic little-endian SoA binary payload.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> serializeDirtyChunkDeltaFrame(
    const DirtyChunkDeltaFrame& frame);

// Deserializes and validates a single dirty-chunk delta frame payload directly from a byte span.
[[nodiscard]] std::expected<DirtyChunkDeltaFrame, std::string> deserializeDirtyChunkDeltaFrame(
    std::span<const std::uint8_t> payloadBytes,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash = std::nullopt);

// Serializes and compresses a single delta frame into a self-contained CRC-32 protected record packet.
[[nodiscard]] std::expected<EncodedDeltaAutosaveRecord, std::string> encodeDeltaAutosaveRecordPacket(
    const DirtyChunkDeltaFrame& frame, int compressionLevel = defaultArchiveCompressionLevel,
    const ZstdDictionaryCodec* compressionDictionary = nullptr);

} // namespace derivean::engine::planetPersistence
