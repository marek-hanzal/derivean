#pragma once

#include "sphere/type/SpherePlanet.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::sim {

class Workers;

inline constexpr uint32_t SphereCheckpointSchemaVersion = 12;

struct SphereCheckpointHeader {
    uint32_t schemaVersion{};
    uint64_t seed{};
    int32_t icoLevel{};
    double ageYears{};
    uint64_t rawPayloadBytes{};
    uint64_t compressedBytes{};
    uint32_t payloadCrc32{};
};

// Serializes the complete authoritative physical state of a SpherePlanet into a
// versioned, CRC32-checked, LZ-compressed binary checkpoint. Immutable mesh/mantle
// caches are omitted and reconstructed deterministically on load.
std::vector<uint8_t> serializeSpherePlanet(const SpherePlanet& planet);

// Reads and validates only the checkpoint header without decompressing the payload.
std::optional<SphereCheckpointHeader> peekSphereCheckpoint(std::span<const uint8_t> bytes);

// Deserializes and verifies a checkpoint, reconstructing immutable grid/mantle caches.
// Returns std::nullopt on version mismatch, truncation, or CRC failure.
std::optional<SpherePlanet> deserializeSpherePlanet(std::span<const uint8_t> bytes, Workers* workers = nullptr);

} // namespace derivean::sim
