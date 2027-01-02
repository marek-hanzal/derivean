#pragma once

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SubcellSamplingContext.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::terrain::sparseSdf::detail {

[[nodiscard]] inline std::uint32_t computeSubcellRingStorageOffset(std::uint32_t ringIndex) noexcept {
    return (ringIndex - sparseSdfSubcellElevationFirstRingIndex) * sparseSdfClipmapCellsPerRing;
}

[[nodiscard]] inline float sampleSubcellLocalReliefMeters(
    double eastMeters, double southMeters, double baseElevationFilterWidthMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState,
    const SubcellSamplingContext& cellContext) noexcept {
    const core::Vector3Double unitDirection =
        chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
    const engine::terrainArchetypes::ArchetypeLandCornerElevationSample elevationSample =
        engine::terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
            unitDirection, cellContext.worldContext, cellContext.regionalWeights, 1.0, baseElevationFilterWidthMeters,
            nullptr, nullptr, stratigraphyState, false, &cellContext.multiscaleContext);
    if (!elevationSample.valid) {
        return 0.0f;
    }
    return static_cast<float>(elevationSample.solidBedElevationMeters - cellContext.baseOffsetMeters);
}

[[nodiscard]] inline SubcellRawElevationTriple evaluateClipmapCellSubcellRawElevations(
    double eastMeters, double southMeters, float cellSpacingMeters, float effectiveElevationSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState,
    const SubcellSamplingContext& cellContext) noexcept {
    if (!cellContext.valid) {
        return SubcellRawElevationTriple{};
    }
    const double halfStepMeters = 0.5 * static_cast<double>(cellSpacingMeters);
    const double filterWidthMeters = std::max(engine::terrainArchetypes::canonicalSurfaceBaseElevationFilterWidthMeters,
                                              static_cast<double>(effectiveElevationSpacingMeters));
    return SubcellRawElevationTriple{
        .cornerReliefMeters = cellContext.cornerReliefMeters,
        .eastMidpointReliefMeters =
            sampleSubcellLocalReliefMeters(eastMeters + halfStepMeters, southMeters, filterWidthMeters, explorer,
                                           planetRadiusMeters, stratigraphyState, cellContext),
        .southMidpointReliefMeters =
            sampleSubcellLocalReliefMeters(eastMeters, southMeters + halfStepMeters, filterWidthMeters, explorer,
                                           planetRadiusMeters, stratigraphyState, cellContext),
        .centerReliefMeters =
            sampleSubcellLocalReliefMeters(eastMeters + halfStepMeters, southMeters + halfStepMeters, filterWidthMeters,
                                           explorer, planetRadiusMeters, stratigraphyState, cellContext),
        .valid = true,
    };
}

[[nodiscard]] inline std::uint16_t encodeClampedResidualBinary16(float residualMeters) noexcept {
    if (!std::isfinite(residualMeters) || std::abs(residualMeters) < 1.0e-3f) {
        return 0U;
    }
    return engine::branchlessMath::encodeFloatToBinary16Branchless(std::clamp(residualMeters, -32768.0f, 32768.0f));
}

// Packs exact C^0 binary16 midpoint residuals for every solid-dirty cell and its west/north/northwest neighbors whose
// shared edge or interior sub-cell just became valid, zeroing toroidal outer-boundary edges and live-override cells.
inline void packClipmapSubcellResidualsForDirtyRing(
    ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex, std::int32_t targetOriginX,
    std::int32_t targetOriginZ, std::span<const std::array<std::uint64_t, 2U>> solidDirtyRowColumnMasks,
    std::span<std::array<std::uint64_t, 2U>> uploadDirtyRowColumnMasksInOut) noexcept {
    if (!clipmapRingUsesSubcellElevation(ringIndex) ||
        clipmapState.ringSubcellRawElevations.size() < sparseSdfSubcellElevationCellCount) {
        return;
    }
    const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    auto* const ringCells = clipmapState.cpuCells.data() + ring.bufferBaseCellOffset;
    const auto* const ringSubcells =
        clipmapState.ringSubcellRawElevations.data() + computeSubcellRingStorageOffset(ringIndex);
    const std::uint32_t ringTileOffset = computeColumnContextEnvelopeRingTileOffset(ringIndex);
    const std::span<ColumnContextSpatialEnvelopeTile> ringTiles{
        clipmapState.mortonEnvelopeTiles.data() + ringTileOffset, sparseSdfClipmapEnvelopeTilesPerRing};
    std::array<std::uint64_t, 4U> modifiedEnvelopeTileMasks{};

    const auto isCellDirty = [&](std::uint32_t wrappedX, std::uint32_t wrappedZ) noexcept -> bool {
        return ((solidDirtyRowColumnMasks[wrappedZ][wrappedX >> 6U] >> (wrappedX & 63U)) & 1ULL) != 0ULL;
    };
    const auto hasLiveOverride = [](const GpuColumnContextCell& cell) noexcept -> bool {
        const std::uint32_t flags = (cell.packedMetadata >> 24U) & sparseSdfColumnFlagsBitMask;
        return (flags & sparseSdfColumnFlagLiveDepositedOverride) != 0U;
    };

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const bool hasSouthNeighbor = (localZ + 1U < side);
        const std::uint32_t wrappedZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(localZ)) & mask;
        const std::uint32_t southWrappedZ =
            hasSouthNeighbor
                ? (static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(localZ + 1U)) & mask)
                : wrappedZ;
        const bool anyRowDirty =
            (solidDirtyRowColumnMasks[wrappedZ][0U] | solidDirtyRowColumnMasks[wrappedZ][1U] |
             (hasSouthNeighbor
                  ? (solidDirtyRowColumnMasks[southWrappedZ][0U] | solidDirtyRowColumnMasks[southWrappedZ][1U])
                  : 0ULL)) != 0ULL;
        if (!anyRowDirty) {
            continue;
        }
        const std::uint32_t tileZBits =
            static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrappedZ >> 3U]) << 1U;
        const std::uint32_t intraRowOffset = (wrappedZ & 7U) << 3U;

        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const bool hasEastNeighbor = (localX + 1U < side);
            const std::uint32_t wrappedX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX)) & mask;
            const std::uint32_t eastWrappedX =
                hasEastNeighbor
                    ? (static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX + 1U)) & mask)
                    : wrappedX;
            const bool touched = isCellDirty(wrappedX, wrappedZ) ||
                                 (hasEastNeighbor && isCellDirty(eastWrappedX, wrappedZ)) ||
                                 (hasSouthNeighbor && isCellDirty(wrappedX, southWrappedZ)) ||
                                 (hasEastNeighbor && hasSouthNeighbor && isCellDirty(eastWrappedX, southWrappedZ));
            if (!touched) {
                continue;
            }

            const std::uint32_t slot00 = wrappedZ * side + wrappedX;
            GpuColumnContextCell& cell00 = ringCells[slot00];
            const SubcellRawElevationTriple& subcell00 = ringSubcells[slot00];
            std::uint32_t packedEastSouth = 0U;
            std::uint32_t packedCenter = 0U;
            float maximumPositiveExcursion = 0.0f;
            float maximumNegativeExcursion = 0.0f;

            if (subcell00.valid && !hasLiveOverride(cell00)) {
                const float elevation00 = cell00.elevationAndWater.x;
                const std::uint32_t slot10 = wrappedZ * side + eastWrappedX;
                const std::uint32_t slot01 = southWrappedZ * side + wrappedX;
                const std::uint32_t slot11 = southWrappedZ * side + eastWrappedX;
                const GpuColumnContextCell& cell10 = ringCells[slot10];
                const GpuColumnContextCell& cell01 = ringCells[slot01];
                const GpuColumnContextCell& cell11 = ringCells[slot11];
                const SubcellRawElevationTriple& subcell10 = ringSubcells[slot10];
                const SubcellRawElevationTriple& subcell01 = ringSubcells[slot01];
                const SubcellRawElevationTriple& subcell11 = ringSubcells[slot11];
                std::uint16_t residualEastBits = 0U;
                std::uint16_t residualSouthBits = 0U;
                std::uint16_t residualCenterBits = 0U;
                const bool eastNeighborEligible = hasEastNeighbor && !hasLiveOverride(cell10);
                const bool southNeighborEligible = hasSouthNeighbor && !hasLiveOverride(cell01);
                if (eastNeighborEligible) {
                    const float residualEast = subcell00.eastMidpointReliefMeters -
                                               0.5f * (subcell00.cornerReliefMeters + subcell10.cornerReliefMeters);
                    residualEastBits = encodeClampedResidualBinary16(residualEast);
                    const float reconstructedEast = 0.5f * (elevation00 + cell10.elevationAndWater.x) + residualEast;
                    maximumPositiveExcursion = std::max(maximumPositiveExcursion, reconstructedEast - elevation00);
                    maximumNegativeExcursion = std::max(maximumNegativeExcursion, elevation00 - reconstructedEast);
                }
                if (southNeighborEligible) {
                    const float residualSouth = subcell00.southMidpointReliefMeters -
                                                0.5f * (subcell00.cornerReliefMeters + subcell01.cornerReliefMeters);
                    residualSouthBits = encodeClampedResidualBinary16(residualSouth);
                    const float reconstructedSouth = 0.5f * (elevation00 + cell01.elevationAndWater.x) + residualSouth;
                    maximumPositiveExcursion = std::max(maximumPositiveExcursion, reconstructedSouth - elevation00);
                    maximumNegativeExcursion = std::max(maximumNegativeExcursion, elevation00 - reconstructedSouth);
                }
                if (eastNeighborEligible && southNeighborEligible && !hasLiveOverride(cell11)) {
                    const float bilinearRelief = 0.25f * (subcell00.cornerReliefMeters + subcell10.cornerReliefMeters +
                                                          subcell01.cornerReliefMeters + subcell11.cornerReliefMeters);
                    const float residualCenter = subcell00.centerReliefMeters - bilinearRelief;
                    residualCenterBits = encodeClampedResidualBinary16(residualCenter);
                    const float reconstructedCenter =
                        0.25f * (elevation00 + cell10.elevationAndWater.x + cell01.elevationAndWater.x +
                                 cell11.elevationAndWater.x) +
                        residualCenter;
                    maximumPositiveExcursion = std::max(maximumPositiveExcursion, reconstructedCenter - elevation00);
                    maximumNegativeExcursion = std::max(maximumNegativeExcursion, elevation00 - reconstructedCenter);
                }
                packedEastSouth = static_cast<std::uint32_t>(residualEastBits) |
                                  (static_cast<std::uint32_t>(residualSouthBits) << 16U);
                packedCenter = static_cast<std::uint32_t>(residualCenterBits);
            }

            if (cell00.packedSubcellResidualsEastSouth != packedEastSouth ||
                cell00.packedSubcellResidualCenterAndReserved != packedCenter) {
                cell00.packedSubcellResidualsEastSouth = packedEastSouth;
                cell00.packedSubcellResidualCenterAndReserved = packedCenter;
                uploadDirtyRowColumnMasksInOut[wrappedZ][wrappedX >> 6U] |= (1ULL << (wrappedX & 63U));
            }
            if (maximumPositiveExcursion > 0.0f || maximumNegativeExcursion > 0.0f) {
                const std::uint32_t tileIndex = tileZBits | spatialLayout::morton2DDilatedNibbleTable[wrappedX >> 3U];
                const std::uint32_t intraCell = intraRowOffset | (wrappedX & 7U);
                ColumnContextSpatialEnvelopeTile& tile = ringTiles[tileIndex];
                if (maximumPositiveExcursion > tile.upwardMarginsMeters[intraCell]) {
                    tile.upwardMarginsMeters[intraCell] = maximumPositiveExcursion;
                    markColumnContextEnvelopeTileDirty(modifiedEnvelopeTileMasks, tileIndex);
                }
                if (maximumNegativeExcursion > tile.downwardMarginsMeters[intraCell]) {
                    tile.downwardMarginsMeters[intraCell] = maximumNegativeExcursion;
                    markColumnContextEnvelopeTileDirty(modifiedEnvelopeTileMasks, tileIndex);
                }
            }
        }
    }
    refreshDirtyColumnContextEnvelopeTileSummaries(ringTiles, modifiedEnvelopeTileMasks);
}

} // namespace derivean::terrain::sparseSdf::detail
