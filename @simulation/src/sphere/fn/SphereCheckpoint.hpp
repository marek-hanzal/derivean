#pragma once

#include "planet/type/Planet.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::sim {

// Binary serialization format version (bumped strictly when the wire layout changes).
inline constexpr uint32_t SphereCheckpointSchemaVersion = 20;
// Planetary physics model version (bumped whenever planetary physics equations, constants,
// or order-of-operations change so stale disk checkpoints are never silently resumed).
inline constexpr uint32_t SpherePhysicsModelVersion = 3;

struct SphereCheckpointHeader {
    uint32_t schemaVersion{};
    uint32_t physicsModelVersion{};
    uint64_t seed{};
    int32_t icoLevel{};
    double ageYears{};
    uint64_t rawPayloadBytes{};
    uint64_t compressedBytes{};
    uint32_t payloadCrc32{};
};

enum class SphereCheckpointStatus : uint8_t {
    Ok,
    InvalidHeader,
    SchemaVersionMismatch,
    PhysicsModelMismatch,
    TruncatedPayload,
    CorruptPayload,
};

struct SphereCheckpointLoadResult {
    SphereCheckpointStatus status{SphereCheckpointStatus::InvalidHeader};
    std::optional<SphereCheckpointHeader> header;
    std::optional<planet::Planet> planet;
};

// Serializes the complete authoritative physical state of a SpherePlanet into a
// versioned, CRC32-checked, LZ-compressed binary checkpoint. Immutable mesh/mantle
// caches are omitted and reconstructed deterministically on load.
std::vector<uint8_t> serializeSpherePlanet(
    const planet::Planet& planet,
    uint32_t physicsModelVersion = SpherePhysicsModelVersion);

// Reads and validates the binary header format without decompressing the payload.
// Callers inspecting headers can compare `header->physicsModelVersion` against
// `SpherePhysicsModelVersion` to diagnose stale-physics checkpoints.
std::optional<SphereCheckpointHeader> peekSphereCheckpoint(std::span<const uint8_t> bytes);

// Deserializes and verifies a checkpoint, requiring exact schema and physicsModelVersion
// matches and returning an explicit status diagnostic on rejection.
SphereCheckpointLoadResult loadSphereCheckpoint(
    std::span<const uint8_t> bytes,
    core::Workers* workers = nullptr,
    uint32_t expectedPhysicsModelVersion = SpherePhysicsModelVersion);

// Deserializes and verifies a checkpoint, reconstructing immutable grid/mantle caches.
// Returns std::nullopt on schema or physicsModelVersion mismatch, truncation, or CRC failure.
std::optional<planet::Planet> deserializeSpherePlanet(
    std::span<const uint8_t> bytes,
    core::Workers* workers = nullptr,
    uint32_t expectedPhysicsModelVersion = SpherePhysicsModelVersion);

} // namespace derivean::sim
