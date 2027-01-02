#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::simulation::planetColumns {

// Builds non-owning SoA output pointers once per pass for chunk/block-tiled stratigraphy derived refreshes.
[[nodiscard]] columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers buildStratigraphyDerivedOutputBuffers(
    PlanetColumns& columns) noexcept;

// Refreshes every column with a set bit in mutatedMask over [blockBegin, blockBegin + 64) by coalescing contiguous
// runs into L1-tiled evaluateAndWriteColumnStratigraphyDerivedRange calls (0-ULP bit-identical to per-column calls).
inline void refreshMutatedColumnStratigraphyMaskInBlock(
    columnStratigraphy::ColumnStratigraphyState& stratigraphy, std::size_t blockBegin, std::uint64_t mutatedMask,
    const columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    while (mutatedMask != 0ULL) {
        const unsigned int runBeginOffset = static_cast<unsigned int>(std::countr_zero(mutatedMask));
        const unsigned int runLength = static_cast<unsigned int>(std::countr_one(mutatedMask >> runBeginOffset));
        columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRange(
            stratigraphy, blockBegin + runBeginOffset, blockBegin + runBeginOffset + runLength, outputs);
        const unsigned int runEndOffset = runBeginOffset + runLength;
        if (runEndOffset >= 64U) {
            break;
        }
        mutatedMask &= (~0ULL) << runEndOffset;
    }
}

// Iterates contiguous runs of mutated columns within a sorted ascending active tile without touching coarse columns.
template <typename RefreshRangeCallback>
inline void forEachMutatedContiguousColumnRun(std::span<const std::uint32_t> tileColumnIndices,
                                              std::uint64_t mutatedMask, RefreshRangeCallback&& refreshRange) noexcept {
    while (mutatedMask != 0ULL) {
        const unsigned int firstOffset = static_cast<unsigned int>(std::countr_zero(mutatedMask));
        const std::uint32_t firstColumnIndex = tileColumnIndices[firstOffset];
        unsigned int runEndOffset = firstOffset + 1U;
        while (runEndOffset < tileColumnIndices.size() && ((mutatedMask & (1ULL << runEndOffset)) != 0ULL) &&
               tileColumnIndices[runEndOffset] == firstColumnIndex + (runEndOffset - firstOffset)) {
            ++runEndOffset;
        }
        refreshRange(firstColumnIndex, firstColumnIndex + (runEndOffset - firstOffset));
        if (runEndOffset >= 64U) {
            break;
        }
        mutatedMask &= (~0ULL) << runEndOffset;
    }
}

// Refreshes every mutated column from a sorted ascending tile of active column indices, coalescing consecutive runs
// into L1-tiled evaluateAndWriteColumnStratigraphyDerivedRange calls without touching untouched coarse columns.
inline void refreshMutatedColumnStratigraphyForTileIndices(
    columnStratigraphy::ColumnStratigraphyState& stratigraphy, std::span<const std::uint32_t> tileColumnIndices,
    std::uint64_t mutatedMask, const columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    forEachMutatedContiguousColumnRun(tileColumnIndices, mutatedMask,
                                      [&](std::uint32_t beginColumnIndex, std::uint32_t endColumnIndex) noexcept {
                                          columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRange(
                                              stratigraphy, beginColumnIndex, endColumnIndex, outputs);
                                      });
}

// Pointer-hoisted active-tile variant avoiding per-run layer pointer reconstruction during sparse local time-stepping
// advection flushes.
inline void refreshMutatedColumnStratigraphyForTileIndicesWithPointers(
    columnStratigraphy::ColumnStratigraphyState& stratigraphy,
    const columnStratigraphy::detail::StratigraphicLayerReadPointers* layerPointers, std::uint32_t allocatedLayerCount,
    std::span<const std::uint32_t> tileColumnIndices, std::uint64_t mutatedMask,
    const columnStratigraphy::ColumnStratigraphyDerivedOutputBuffers& outputs) noexcept {
    forEachMutatedContiguousColumnRun(
        tileColumnIndices, mutatedMask, [&](std::uint32_t beginColumnIndex, std::uint32_t endColumnIndex) noexcept {
            columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedRangeWithPointers(
                stratigraphy, layerPointers, allocatedLayerCount, beginColumnIndex, endColumnIndex, outputs);
        });
}

// Authoritative single refresh point synchronizing one column's hot derived 2D aggregate arrays, exposed-surface mask,
// Airy elevation, layered hydrostatic GPE moment, and serial thermal resistance directly from columns.stratigraphy.
void refreshColumnDerivedAggregatesFromStratigraphy(PlanetColumns& columns, std::size_t columnIndex) noexcept;

// Refreshes all columns' derived 2D arrays deterministically from columns.stratigraphy (1T == NT).
void refreshAllDerivedColumnAggregatesFromStratigraphy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

// Returns pore fluid liberated from crustal horizons onto columnIndex without breaking the glaciated continental-ice
// invariant (waterMass == 0 && surfaceIceMass > 0) or altering frozen ice mass / fusion latent enthalpy.
inline void returnLiberatedPoreFluidToColumn(PlanetColumns& columns, std::size_t columnIndex,
                                             double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return;
    }
    const bool hasIce =
        columnIndex < columns.surfaceIceMassKilograms.size() && columns.surfaceIceMassKilograms[columnIndex] > 0.0;
    if (columns.waterMassKilograms[columnIndex] == 0.0 && hasIce) {
        const double existingIce = columns.surfaceIceMassKilograms[columnIndex];
        const double updatedWater = existingIce + fluidMassKilograms;
        columns.waterMassKilograms[columnIndex] = updatedWater;
        if (columnIndex < columns.surfaceIceFraction.size()) {
            columns.surfaceIceFraction[columnIndex] = std::clamp(existingIce / updatedWater, 0.0, 1.0);
        }
    } else {
        columns.waterMassKilograms[columnIndex] += fluidMassKilograms;
        if (hasIce && columnIndex < columns.surfaceIceFraction.size() &&
            columns.waterMassKilograms[columnIndex] > 0.0) {
            columns.surfaceIceFraction[columnIndex] = std::clamp(
                columns.surfaceIceMassKilograms[columnIndex] / columns.waterMassKilograms[columnIndex], 0.0, 1.0);
        }
    }
}

// Returns liberated pore fluid to columnIndex when submerged (waterMass > 0) or atmosphere is disabled; on dry or
// glaciated subaerial land with an active atmosphere, returns the runoff seepage mass to be accumulated
// deterministically into columns.atmosphere.condensedSurfaceWaterMassKilograms so dry continents never accumulate
// phantom puddles or break grounded continental ice (waterMass == 0 && surfaceIceMass > 0).
[[nodiscard]] inline double returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(PlanetColumns& columns,
                                                                               std::size_t columnIndex,
                                                                               double fluidMassKilograms) noexcept {
    if (!(fluidMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return 0.0;
    }
    if (columns.parameters.enableAtmosphere && columns.waterMassKilograms[columnIndex] == 0.0) {
        return fluidMassKilograms;
    }
    returnLiberatedPoreFluidToColumn(columns, columnIndex, fluidMassKilograms);
    return 0.0;
}

// Withdraws unfrozen surface water into newly deposited subaqueous pore space while preserving surfaceIceMass <=
// waterMass and keeping surfaceIceFraction synchronized.
inline void withdrawUnfrozenSurfaceWaterForPoreSaturation(PlanetColumns& columns, std::size_t columnIndex,
                                                          double requestedWaterMassKilograms) noexcept {
    if (!(requestedWaterMassKilograms > 0.0) || columnIndex >= columns.waterMassKilograms.size()) {
        return;
    }
    const double currentIce =
        columnIndex < columns.surfaceIceMassKilograms.size() ? columns.surfaceIceMassKilograms[columnIndex] : 0.0;
    const double currentWater = columns.waterMassKilograms[columnIndex];
    const double unfrozenWater = std::max(0.0, currentWater - currentIce);
    const double withdrawnWater = std::min(unfrozenWater, requestedWaterMassKilograms);
    const double updatedWater = std::max(currentIce, currentWater - withdrawnWater);
    columns.waterMassKilograms[columnIndex] = updatedWater;
    if (currentIce > 0.0 && updatedWater > 0.0 && columnIndex < columns.surfaceIceFraction.size()) {
        columns.surfaceIceFraction[columnIndex] = std::clamp(currentIce / updatedWater, 0.0, 1.0);
    }
}

} // namespace derivean::simulation::planetColumns
