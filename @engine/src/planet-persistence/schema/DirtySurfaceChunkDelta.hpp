#pragma once

#include "planet-persistence/schema/SurfaceChunkKey.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::planetPersistence {

// Conserved per-cell physical delta relative to the immutable `.drvplanet` base state.
struct SurfaceChunkCellDelta {
    std::uint16_t localCellIndex = 0U;
    std::uint16_t materialConstituentIdentifier = 0U;
    float heightDeltaMeters = 0.0f;
    float materialMassDeltaKilograms = 0.0f;
    float thermalEnergyDeltaJoules = 0.0f;
    float poreFluidMassDeltaKilograms = 0.0f;
    float brittleDamageDelta = 0.0f;

    bool operator==(const SurfaceChunkCellDelta&) const = default;
};

// Authoritative persisted state delta for one modified local surface chunk relative to `.drvplanet`.
struct DirtySurfaceChunkDelta {
    SurfaceChunkKey chunkKey{};
    std::uint64_t dirtyGeneration = 0U;
    std::uint64_t lastModifiedSequenceIdentifier = 0U;
    std::uint32_t editFlags = 0U;
    std::vector<SurfaceChunkCellDelta> cellDeltas{};

    bool operator==(const DirtySurfaceChunkDelta&) const = default;
};

} // namespace derivean::engine::planetPersistence
