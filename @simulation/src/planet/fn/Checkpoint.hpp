#pragma once

#include "planet/type/Planet.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::planet {

// Binary serialization format version (bumped strictly when the wire layout changes).
inline constexpr uint32_t CheckpointSchemaVersion = 25;
// Planetary physics model version (bumped whenever planetary physics equations, constants,
// or order-of-operations change so stale disk checkpoints are never silently resumed).
inline constexpr uint32_t PhysicsModelVersion = 10;

struct CheckpointHeader {
    uint32_t schemaVersion{};
    uint32_t physicsModelVersion{};
    uint64_t seed{};
    int32_t icoLevel{};
    double ageYears{};
    uint64_t rawPayloadBytes{};
    uint64_t compressedBytes{};
    uint32_t payloadCrc32{};
};

enum class CheckpointStatus : uint8_t {
    Ok,
    InvalidHeader,
    SchemaVersionMismatch,
    PhysicsModelMismatch,
    TruncatedPayload,
    CorruptPayload,
};

struct CheckpointLoadResult {
    CheckpointStatus status{CheckpointStatus::InvalidHeader};
    std::optional<CheckpointHeader> header;
    std::optional<Planet> planet;
};

// Serializes the complete authoritative physical state of a Planet into a
// versioned, CRC32-checked, LZ-compressed binary checkpoint. Immutable mesh/mantle
// caches are omitted and reconstructed deterministically on load.
std::vector<uint8_t> serializePlanet(
    const Planet& planet,
    uint32_t physicsModelVersion = PhysicsModelVersion);

// Reads and validates the binary header format without decompressing the payload.
// Callers inspecting headers can compare `header->physicsModelVersion` against
// `PhysicsModelVersion` to diagnose stale-physics checkpoints.
std::optional<CheckpointHeader> peekCheckpoint(std::span<const uint8_t> bytes);

// Deserializes and verifies a checkpoint, requiring exact schema and physicsModelVersion
// matches and returning an explicit status diagnostic on rejection.
CheckpointLoadResult loadCheckpoint(
    std::span<const uint8_t> bytes,
    core::Workers* workers = nullptr,
    uint32_t expectedPhysicsModelVersion = PhysicsModelVersion);

// Deserializes and verifies a checkpoint, reconstructing immutable grid/mantle caches.
// Returns std::nullopt on schema or physicsModelVersion mismatch, truncation, or CRC failure.
std::optional<Planet> deserializePlanet(
    std::span<const uint8_t> bytes,
    core::Workers* workers = nullptr,
    uint32_t expectedPhysicsModelVersion = PhysicsModelVersion);

} // namespace derivean::planet
