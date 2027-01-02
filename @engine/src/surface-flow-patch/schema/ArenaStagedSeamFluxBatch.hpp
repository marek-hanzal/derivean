#pragma once

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Offset-indexed seam flux record referencing a contiguous scratch-arena payload slab (immune to reallocation and zero
// heap allocations per substep).
struct ArenaStagedSeamFluxEntry {
    WorldSurfaceFlowSeamKey seamKey{};
    std::uint64_t canonicalSubstepIndex = 0U;
    std::uint32_t edgeSlotCount = 0U;
    bool isExplicitZero = true;
    std::size_t payloadDoubleOffset = 0U;
};

// Scratch-arena-backed storage for per-substep coupled and deferred outer seam flux entries before atomic validation
// and commit.
struct ArenaStagedSeamFluxBatch {
    frameArena::ArenaVector<ArenaStagedSeamFluxEntry> entries;
    frameArena::ArenaVector<double> payloadDoubles;

    explicit ArenaStagedSeamFluxBatch(frameArena::LinearBumpArena& arena) noexcept
        : entries(frameArena::LinearArenaAllocator<ArenaStagedSeamFluxEntry>(arena)),
          payloadDoubles(frameArena::LinearArenaAllocator<double>(arena)) {
    }

    void reserveAdditionalCapacity(std::size_t additionalEntryCount, std::size_t additionalPayloadDoubleCount) {
        entries.reserve(entries.size() + additionalEntryCount);
        payloadDoubles.reserve(payloadDoubles.size() + additionalPayloadDoubleCount);
    }

    [[nodiscard]] SurfaceFlowSeamFluxView buildFluxView(const ArenaStagedSeamFluxEntry& entry) const noexcept {
        if (entry.isExplicitZero) {
            return SurfaceFlowSeamFluxView{
                .canonicalSubstepIndex = entry.canonicalSubstepIndex,
                .edgeSlotCount = entry.edgeSlotCount,
                .isExplicitZero = true,
            };
        }
        const std::size_t slotCount = entry.edgeSlotCount;
        const double* basePointer = payloadDoubles.data() + entry.payloadDoubleOffset;
        return SurfaceFlowSeamFluxView{
            .canonicalSubstepIndex = entry.canonicalSubstepIndex,
            .edgeSlotCount = entry.edgeSlotCount,
            .isExplicitZero = false,
            .edgeVolumeFluxesCubicMeters = std::span<const double>(basePointer, slotCount),
            .edgeMassFluxesKilograms = std::span<const double>(basePointer + slotCount, slotCount),
            .edgeBulkEnthalpyFluxesJoules = std::span<const double>(basePointer + 2U * slotCount, slotCount),
            .edgeSkinEnthalpyFluxesJoules = std::span<const double>(basePointer + 3U * slotCount, slotCount),
        };
    }
};

} // namespace derivean::engine::surfaceFlowPatch
