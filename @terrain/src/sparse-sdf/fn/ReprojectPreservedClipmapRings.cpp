#include "sparse-sdf/fn/ReprojectPreservedClipmapRings.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/EmitDirtyClipmapSpans.hpp"
#include "spatial-layout/fn/SpatialMdspanViews.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::terrain::sparseSdf::detail {

bool tryShiftPreservedClipmapRingOrigins(ColumnContextClipmapState& clipmapState, std::uint32_t minimumActiveRing,
                                         const PreviousChartFrameBasis& previousBasis,
                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                         double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    std::array<glm::vec2, sparseSdfClipmapRingCount> shiftedOrigins{};
    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        const double spacing = static_cast<double>(ring.cellSpacingMeters);
        const double halfSpan = 0.5 * static_cast<double>(ring.gridSide) * spacing;
        const double oldOriginEast = ring.hasPreservedOriginChartMeters
                                         ? static_cast<double>(ring.preservedOriginEastMeters)
                                         : (static_cast<double>(ring.originCellX) * spacing);
        const double oldOriginSouth = ring.hasPreservedOriginChartMeters
                                          ? static_cast<double>(ring.preservedOriginSouthMeters)
                                          : (static_cast<double>(ring.originCellZ) * spacing);
        const double oldCenterEast = oldOriginEast + halfSpan;
        const double oldCenterSouth = oldOriginSouth + halfSpan;
        const glm::dvec3 centerWorldDirection =
            glm::normalize(previousBasis.upAxis + (oldCenterEast / safeRadius) * previousBasis.eastAxis +
                           (oldCenterSouth / safeRadius) * previousBasis.southAxis);
        const double newUpDot = glm::dot(centerWorldDirection, explorer.up);
        if (newUpDot <= 0.5) {
            return false;
        }
        const double newCenterEast = (safeRadius / newUpDot) * glm::dot(centerWorldDirection, explorer.east);
        const double newCenterSouth = (safeRadius / newUpDot) * glm::dot(centerWorldDirection, explorer.south);
        shiftedOrigins[ringIndex] = glm::vec2{
            static_cast<float>(newCenterEast - halfSpan),
            static_cast<float>(newCenterSouth - halfSpan),
        };
    }
    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        ring.preservedOriginEastMeters = shiftedOrigins[ringIndex].x;
        ring.preservedOriginSouthMeters = shiftedOrigins[ringIndex].y;
        ring.hasPreservedOriginChartMeters = true;
    }
    return true;
}

void reprojectPreservedClipmapRing(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                                   std::int32_t targetOriginX, std::int32_t targetOriginZ,
                                   const PreviousChartFrameBasis& previousBasis,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                   std::span<GpuColumnContextCell> previousRingSnapshot,
                                   std::span<ColumnContextSpatialEnvelopeTile> previousMortonEnvelopeTileSnapshot,
                                   std::vector<DirtyClipmapBufferSpan>& dirtySpansOut) {
    ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    const std::uint32_t ringCellCount = side * side;
    const std::uint32_t ringBase = ring.bufferBaseCellOffset;
    const auto baseOffset = static_cast<std::ptrdiff_t>(ringBase);
    const std::uint32_t ringTileOffset = computeColumnContextEnvelopeRingTileOffset(ringIndex);
    const auto tileBaseOffset = static_cast<std::ptrdiff_t>(ringTileOffset);
    std::copy_n(clipmapState.cpuCells.begin() + baseOffset, ringCellCount, previousRingSnapshot.begin());
    std::copy_n(clipmapState.mortonEnvelopeTiles.begin() + tileBaseOffset, sparseSdfClipmapEnvelopeTilesPerRing,
                previousMortonEnvelopeTileSnapshot.begin());
    const std::span<ColumnContextSpatialEnvelopeTile> destinationRingTiles{
        clipmapState.mortonEnvelopeTiles.data() + ringTileOffset, sparseSdfClipmapEnvelopeTilesPerRing};
    const std::uint32_t tileSide = side >> spatialLayout::tiledGrid2DTileDimensionShift;
    const auto sourceTilesView = spatialLayout::makeMortonMdspan(
        std::span<const ColumnContextSpatialEnvelopeTile>(previousMortonEnvelopeTileSnapshot), tileSide, tileSide);
    const auto destinationTilesView = spatialLayout::makeMortonMdspan(destinationRingTiles, tileSide, tileSide);

    const std::int32_t previousOriginX = ring.originCellX;
    const std::int32_t previousOriginZ = ring.originCellZ;
    const double spacing = static_cast<double>(ring.cellSpacingMeters);
    const double previousOriginEast = ring.hasPreservedOriginChartMeters
                                          ? static_cast<double>(ring.preservedOriginEastMeters)
                                          : (static_cast<double>(previousOriginX) * spacing);
    const double previousOriginSouth = ring.hasPreservedOriginChartMeters
                                           ? static_cast<double>(ring.preservedOriginSouthMeters)
                                           : (static_cast<double>(previousOriginZ) * spacing);
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double inverseRadius = 1.0 / safeRadius;

    const double upDotPreviousUp = glm::dot(explorer.up, previousBasis.upAxis);
    const double eastDotPreviousUp = glm::dot(explorer.east, previousBasis.upAxis);
    const double southDotPreviousUp = glm::dot(explorer.south, previousBasis.upAxis);
    const double upDotPreviousEast = glm::dot(explorer.up, previousBasis.eastAxis);
    const double eastDotPreviousEast = glm::dot(explorer.east, previousBasis.eastAxis);
    const double southDotPreviousEast = glm::dot(explorer.south, previousBasis.eastAxis);
    const double upDotPreviousSouth = glm::dot(explorer.up, previousBasis.southAxis);
    const double eastDotPreviousSouth = glm::dot(explorer.east, previousBasis.southAxis);
    const double southDotPreviousSouth = glm::dot(explorer.south, previousBasis.southAxis);

    const auto rotateEastToNewEast = static_cast<float>(eastDotPreviousEast);
    const auto rotateSouthToNewEast = static_cast<float>(eastDotPreviousSouth);
    const auto rotateEastToNewSouth = static_cast<float>(southDotPreviousEast);
    const auto rotateSouthToNewSouth = static_cast<float>(southDotPreviousSouth);
    const auto maximumLocalIndex = static_cast<std::int32_t>(side - 1U);

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t newCellZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const std::uint32_t newWrapZ = static_cast<std::uint32_t>(newCellZ) & mask;
        const double newSouthNormalized = (static_cast<double>(newCellZ) * spacing) * inverseRadius;
        const double rowPreviousUp = upDotPreviousUp + newSouthNormalized * southDotPreviousUp;
        const double rowPreviousEast = upDotPreviousEast + newSouthNormalized * southDotPreviousEast;
        const double rowPreviousSouth = upDotPreviousSouth + newSouthNormalized * southDotPreviousSouth;
        const std::uint32_t destinationRowBase = ringBase + newWrapZ * side;
        const std::uint32_t destinationTileZ = newWrapZ >> 3U;
        const std::uint32_t destinationIntraRow = (newWrapZ & 7U) << 3U;

        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t newCellX = targetOriginX + static_cast<std::int32_t>(localX);
            const std::uint32_t newWrapX = static_cast<std::uint32_t>(newCellX) & mask;
            const double newEastNormalized = (static_cast<double>(newCellX) * spacing) * inverseRadius;
            const double projectedPreviousUp = std::max(rowPreviousUp + newEastNormalized * eastDotPreviousUp, 0.1);
            const double projectedPreviousEast =
                safeRadius * (rowPreviousEast + newEastNormalized * eastDotPreviousEast) / projectedPreviousUp;
            const double projectedPreviousSouth =
                safeRadius * (rowPreviousSouth + newEastNormalized * eastDotPreviousSouth) / projectedPreviousUp;

            const auto sourceLocalX = std::clamp<std::int32_t>(
                static_cast<std::int32_t>(std::floor((projectedPreviousEast - previousOriginEast) / spacing + 0.5)), 0,
                maximumLocalIndex);
            const auto sourceLocalZ = std::clamp<std::int32_t>(
                static_cast<std::int32_t>(std::floor((projectedPreviousSouth - previousOriginSouth) / spacing + 0.5)),
                0, maximumLocalIndex);
            const std::uint32_t sourceWrapX = static_cast<std::uint32_t>(previousOriginX + sourceLocalX) & mask;
            const std::uint32_t sourceWrapZ = static_cast<std::uint32_t>(previousOriginZ + sourceLocalZ) & mask;
            const std::uint32_t sourceFlatIndex = sourceWrapZ * side + sourceWrapX;
            const std::uint32_t sourceIntraCell = ((sourceWrapZ & 7U) << 3U) | (sourceWrapX & 7U);

            GpuColumnContextCell copiedCell = previousRingSnapshot[sourceFlatIndex];
            const float strikeEast = copiedCell.axesChartVectors.x;
            const float strikeSouth = copiedCell.axesChartVectors.y;
            const float windEast = copiedCell.axesChartVectors.z;
            const float windSouth = copiedCell.axesChartVectors.w;
            copiedCell.axesChartVectors = {
                strikeEast * rotateEastToNewEast + strikeSouth * rotateSouthToNewEast,
                strikeEast * rotateEastToNewSouth + strikeSouth * rotateSouthToNewSouth,
                windEast * rotateEastToNewEast + windSouth * rotateSouthToNewEast,
                windEast * rotateEastToNewSouth + windSouth * rotateSouthToNewSouth,
            };
            const float flowEast = copiedCell.fluidWaveAndFlow.z;
            const float flowSouth = copiedCell.fluidWaveAndFlow.w;
            copiedCell.fluidWaveAndFlow.z = flowEast * rotateEastToNewEast + flowSouth * rotateSouthToNewEast;
            copiedCell.fluidWaveAndFlow.w = flowEast * rotateEastToNewSouth + flowSouth * rotateSouthToNewSouth;
            copiedCell.packedSubcellResidualsEastSouth = 0U;
            copiedCell.packedSubcellResidualCenterAndReserved = 0U;

            const std::uint32_t destinationSlot = destinationRowBase + newWrapX;
            const std::uint32_t destinationIntraCell = destinationIntraRow | (newWrapX & 7U);
            clipmapState.cpuCells[destinationSlot] = copiedCell;
            const ColumnContextSpatialEnvelopeTile& sourceTile = sourceTilesView[sourceWrapZ >> 3U, sourceWrapX >> 3U];
            ColumnContextSpatialEnvelopeTile& destinationTile = destinationTilesView[destinationTileZ, newWrapX >> 3U];
            destinationTile.surfaceElevationsMeters[destinationIntraCell] =
                sourceTile.surfaceElevationsMeters[sourceIntraCell];
            destinationTile.upwardMarginsMeters[destinationIntraCell] = sourceTile.upwardMarginsMeters[sourceIntraCell];
            destinationTile.downwardMarginsMeters[destinationIntraCell] =
                sourceTile.downwardMarginsMeters[sourceIntraCell];
        }
    }

    for (ColumnContextSpatialEnvelopeTile& tile : destinationRingTiles) {
        refreshColumnContextSpatialEnvelopeTileSummary(tile);
    }

    if (ringIndex < sparseSdfLocalFlowBaselineRingCount &&
        clipmapState.baselineFluidCells.size() >= ringBase + ringCellCount) {
        for (std::uint32_t slot = ringBase; slot < ringBase + ringCellCount; ++slot) {
            clipmapState.baselineFluidCells[slot].valid = false;
        }
    }
    if (clipmapRingUsesSubcellElevation(ringIndex) &&
        clipmapState.ringSubcellRawElevations.size() >= sparseSdfSubcellElevationCellCount) {
        const std::uint32_t subcellOffset =
            (ringIndex - sparseSdfSubcellElevationFirstRingIndex) * sparseSdfClipmapCellsPerRing;
        for (std::uint32_t localSlot = 0U; localSlot < ringCellCount; ++localSlot) {
            clipmapState.ringSubcellRawElevations[subcellOffset + localSlot] = SubcellRawElevationTriple{};
        }
    }

    ring.originCellX = targetOriginX;
    ring.originCellZ = targetOriginZ;
    ring.preservedOriginEastMeters = 0.0f;
    ring.preservedOriginSouthMeters = 0.0f;
    ring.hasPreservedOriginChartMeters = false;
    ring.initialized = true;
    refreshRingFluidAndEmissionCounts(clipmapState, ringIndex);
    dirtySpansOut.push_back(DirtyClipmapBufferSpan{
        .firstCellIndex = ringBase,
        .cellCount = ringCellCount,
    });
    clipmapState.lastDirtyCellCount += ringCellCount;
    clipmapState.lastDirtyRingMask |= (1U << ringIndex);
}

} // namespace derivean::terrain::sparseSdf::detail
