#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricWaterFlowImpact.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr std::uint8_t liveOverlayBitBolide = 1U << 0U;
inline constexpr std::uint8_t liveOverlayBitSeismic = 1U << 1U;
inline constexpr std::uint8_t liveOverlayBitMagmaFlow = 1U << 2U;
inline constexpr std::uint8_t liveOverlayBitWaterDrawdown = 1U << 3U;
inline constexpr std::uint8_t liveOverlayBitSeaIceWave = 1U << 4U;
inline constexpr std::uint8_t liveOverlayBitStratifiedContinuum = 1U << 5U;
inline constexpr std::uint8_t liveOverlayBitIncandescentBolide = 1U << 6U;
inline constexpr std::uint8_t liveOverlayBitIncandescentSeismic = 1U << 7U;

struct VolumetricLiveOverlayFootprintOverlap {
    bool touchesLiveBolideCraters = false;
    bool touchesIncandescentLiveBolideCraters = false;
    bool touchesLiveSeismicEdits = false;
    bool touchesIncandescentLiveSeismicEdits = false;
    bool touchesLiveMagmaFlow = false;
    bool touchesLiveWaterDrawdown = false;
    bool touchesLiveSeaIceWave = false;
    bool touchesStratifiedContinuum = false;

    [[nodiscard]] bool anyActive() const noexcept {
        return touchesLiveBolideCraters || touchesLiveSeismicEdits || touchesLiveMagmaFlow ||
               touchesLiveWaterDrawdown || touchesLiveSeaIceWave || touchesStratifiedContinuum;
    }
};

[[nodiscard]] inline std::uint8_t encodeVolumetricLiveOverlayMask(
    const VolumetricLiveOverlayFootprintOverlap& overlap) noexcept {
    return static_cast<std::uint8_t>(
        (overlap.touchesLiveBolideCraters ? liveOverlayBitBolide : 0U) |
        (overlap.touchesIncandescentLiveBolideCraters ? liveOverlayBitIncandescentBolide : 0U) |
        (overlap.touchesLiveSeismicEdits ? liveOverlayBitSeismic : 0U) |
        (overlap.touchesIncandescentLiveSeismicEdits ? liveOverlayBitIncandescentSeismic : 0U) |
        (overlap.touchesLiveMagmaFlow ? liveOverlayBitMagmaFlow : 0U) |
        (overlap.touchesLiveWaterDrawdown ? liveOverlayBitWaterDrawdown : 0U) |
        (overlap.touchesLiveSeaIceWave ? liveOverlayBitSeaIceWave : 0U) |
        (overlap.touchesStratifiedContinuum ? liveOverlayBitStratifiedContinuum : 0U));
}

[[nodiscard]] inline unsigned int computeChangedVolumetricLiveOverlayBits(
    const VolumetricTerrainCacheRevision& previousRevision,
    const VolumetricTerrainCacheRevision& nextRevision) noexcept {
    const bool bolideLedgerChanged = nextRevision.liveBolideLedgerRevision != previousRevision.liveBolideLedgerRevision;
    const bool bolideThermalChanged =
        nextRevision.liveBolideThermalBucketRevision != previousRevision.liveBolideThermalBucketRevision;
    const bool seismicLedgerChanged =
        nextRevision.liveSeismicLedgerRevision != previousRevision.liveSeismicLedgerRevision;
    const bool seismicThermalChanged =
        nextRevision.liveSeismicThermalBucketRevision != previousRevision.liveSeismicThermalBucketRevision;
    return (bolideLedgerChanged ? static_cast<unsigned int>(liveOverlayBitBolide)
                                : (bolideThermalChanged ? static_cast<unsigned int>(liveOverlayBitIncandescentBolide)
                                                        : 0U)) |
           (seismicLedgerChanged ? static_cast<unsigned int>(liveOverlayBitSeismic)
                                 : (seismicThermalChanged ? static_cast<unsigned int>(liveOverlayBitIncandescentSeismic)
                                                          : 0U)) |
           (nextRevision.localFlowPatchRevision != previousRevision.localFlowPatchRevision
                ? static_cast<unsigned int>(liveOverlayBitMagmaFlow)
                : 0U) |
           (nextRevision.localWaterFlowDrawdownSignature != previousRevision.localWaterFlowDrawdownSignature
                ? static_cast<unsigned int>(liveOverlayBitWaterDrawdown)
                : 0U) |
           (nextRevision.localWaterFlowSeaIceWaveSignature != previousRevision.localWaterFlowSeaIceWaveSignature
                ? static_cast<unsigned int>(liveOverlayBitSeaIceWave)
                : 0U) |
           (nextRevision.stratifiedContinuumRevision != previousRevision.stratifiedContinuumRevision
                ? static_cast<unsigned int>(liveOverlayBitStratifiedContinuum)
                : 0U);
}

[[nodiscard]] inline bool hasActiveNonWaterLocalSurfaceFlow(const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    return liveRelief != nullptr && liveRelief->localFlow &&
           surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
           !liveRelief->localFlow->ambientOnly &&
           liveRelief->localFlow->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water;
}

[[nodiscard]] inline VolumetricLiveOverlayFootprintOverlap detectVolumetricLiveOverlayFootprintOverlap(
    const surfaceExplorer::SurfaceRelief* liveRelief, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    bool footprintHasConsolidatedSeaIce = true) noexcept {
    VolumetricLiveOverlayFootprintOverlap overlap{};
    if (liveRelief == nullptr || !(radiusMeters > 0.0)) {
        return overlap;
    }
    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get())) {
        overlap.touchesLiveBolideCraters = surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *liveRelief->liveBolideCraters, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
        if (overlap.touchesLiveBolideCraters) {
            overlap.touchesIncandescentLiveBolideCraters = surfaceBolides::chartBoundsOverlapLiveBolideCraters(
                *liveRelief->liveBolideCraters, explorer, radiusMeters, minimumChartMeters, maximumChartMeters, true);
        }
    }
    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get())) {
        overlap.touchesLiveSeismicEdits = seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *liveRelief->liveSeismicEdits, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
        if (overlap.touchesLiveSeismicEdits) {
            overlap.touchesIncandescentLiveSeismicEdits = seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
                *liveRelief->liveSeismicEdits, explorer, radiusMeters, minimumChartMeters, maximumChartMeters, true);
        }
    }
    if (hasActiveNonWaterLocalSurfaceFlow(liveRelief)) {
        overlap.touchesLiveMagmaFlow = surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(
            *liveRelief->localFlow, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
    } else if (hasActiveWaterLocalSurfaceFlow(liveRelief) &&
               surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*liveRelief->localFlow, explorer, radiusMeters,
                                                                   minimumChartMeters, maximumChartMeters)) {
        overlap.touchesLiveWaterDrawdown = chartBoundsOverlapDrainedWaterFlowCells(
            *liveRelief->localFlow, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
        if (footprintHasConsolidatedSeaIce &&
            hasLocalWaterFlowSeaIcePotential(liveRelief->planetaryCells.get(), *liveRelief->localFlow) &&
            surfaceExplorer::chartBoundsOverlapWetWaterFlowCells(*liveRelief->localFlow, explorer, radiusMeters,
                                                                 minimumChartMeters, maximumChartMeters)) {
            overlap.touchesLiveSeaIceWave = true;
        }
    }
    if (liveRelief->stratifiedContinuumCache && liveRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        overlap.touchesStratifiedContinuum =
            !liveRelief->stratifiedContinuumCache
                 ->collectResidentTilesOverlappingChartBounds(explorer.east, explorer.up, explorer.south, radiusMeters,
                                                              minimumChartMeters, maximumChartMeters)
                 .empty();
    }
    return overlap;
}

[[nodiscard]] inline std::uint8_t computeBrickLiveOverlayMask(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                              const surfaceExplorer::SurfaceExplorer& explorer,
                                                              double radiusMeters,
                                                              const VolumetricTerrainBrickKey& brickKey,
                                                              bool footprintHasConsolidatedSeaIce = true) noexcept {
    if (liveRelief == nullptr || brickKey.brickEdgeMeters == 0U) {
        return 0U;
    }
    const double edgeMeters = static_cast<double>(brickKey.brickEdgeMeters);
    const double borderMeters =
        (edgeMeters / static_cast<double>(volumetricBrickCellsPerSide)) *
        static_cast<double>(volumetricColumnAnchorStrideVoxels * volumetricColumnAnchorBorderRings);
    const VolumetricLiveOverlayFootprintOverlap overlap = detectVolumetricLiveOverlayFootprintOverlap(
        liveRelief, explorer, radiusMeters,
        {static_cast<double>(brickKey.originEastMeters) - borderMeters,
         static_cast<double>(brickKey.originSouthMeters) - borderMeters},
        {static_cast<double>(brickKey.originEastMeters) + edgeMeters + borderMeters,
         static_cast<double>(brickKey.originSouthMeters) + edgeMeters + borderMeters},
        footprintHasConsolidatedSeaIce);
    return encodeVolumetricLiveOverlayMask(overlap);
}

[[nodiscard]] inline bool doesBrickOverlapStratifiedDirtyMutations(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                                   const surfaceExplorer::SurfaceExplorer& explorer,
                                                                   double radiusMeters,
                                                                   std::uint64_t previousStratifiedRevision,
                                                                   const VolumetricTerrainBrickKey& brickKey) noexcept {
    if (liveRelief == nullptr || !liveRelief->stratifiedContinuumCache || brickKey.brickEdgeMeters == 0U) {
        return true;
    }
    const double edgeMeters = static_cast<double>(brickKey.brickEdgeMeters);
    const double voxelSizeMeters = edgeMeters / static_cast<double>(volumetricBrickCellsPerSide);
    const double borderMeters =
        voxelSizeMeters * static_cast<double>(volumetricColumnAnchorStrideVoxels * volumetricColumnAnchorBorderRings);
    return liveRelief->stratifiedContinuumCache->hasLocalizedDirtyMutationOverlap(
        previousStratifiedRevision, explorer.east, explorer.up, explorer.south, radiusMeters,
        {static_cast<double>(brickKey.originEastMeters) - borderMeters,
         static_cast<double>(brickKey.originSouthMeters) - borderMeters},
        {static_cast<double>(brickKey.originEastMeters) + edgeMeters + borderMeters,
         static_cast<double>(brickKey.originSouthMeters) + edgeMeters + borderMeters},
        static_cast<double>(brickKey.originElevationMeters) - voxelSizeMeters,
        static_cast<double>(brickKey.originElevationMeters) + edgeMeters + voxelSizeMeters);
}

[[nodiscard]] inline double computeVolumetricLiveOverlayVerticalExpansionMeters(
    const surfaceExplorer::SurfaceRelief* liveRelief, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    double referenceMinimumBedMeters = 0.0, double referenceMaximumBedMeters = 0.0,
    bool hasReferenceBedRange = false) noexcept {
    if (liveRelief == nullptr || !(radiusMeters > 0.0)) {
        return 0.0;
    }
    double expansionMeters = 0.0;
    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get())) {
        expansionMeters = std::max(expansionMeters, surfaceBolides::computeLiveBolideCraterVerticalExpansionMeters(
                                                        *liveRelief->liveBolideCraters, explorer, radiusMeters,
                                                        minimumChartMeters, maximumChartMeters));
    }
    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get())) {
        expansionMeters = std::max(expansionMeters, seismicMechanics::computeLiveSeismicVerticalExpansionMeters(
                                                        *liveRelief->liveSeismicEdits, explorer, radiusMeters,
                                                        minimumChartMeters, maximumChartMeters));
    }
    if (hasActiveNonWaterLocalSurfaceFlow(liveRelief) &&
        surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*liveRelief->localFlow, explorer, radiusMeters,
                                                            minimumChartMeters, maximumChartMeters)) {
        expansionMeters = std::max(expansionMeters, 4.0 + liveRelief->localFlow->peakSolidifiedThicknessMeters);
    } else if (hasActiveWaterLocalSurfaceFlow(liveRelief) &&
               surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*liveRelief->localFlow, explorer, radiusMeters,
                                                                   minimumChartMeters, maximumChartMeters)) {
        const bool overlapsDrawdown = chartBoundsOverlapDrainedWaterFlowCells(
            *liveRelief->localFlow, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
        const bool overlapsSeaIceWave =
            hasLocalWaterFlowSeaIcePotential(liveRelief->planetaryCells.get(), *liveRelief->localFlow) &&
            surfaceExplorer::chartBoundsOverlapWetWaterFlowCells(*liveRelief->localFlow, explorer, radiusMeters,
                                                                 minimumChartMeters, maximumChartMeters);
        if (overlapsDrawdown || overlapsSeaIceWave) {
            expansionMeters =
                std::max(expansionMeters, 2.0 + std::max(0.0, liveRelief->localFlow->peakWaveHeightMeters));
        }
    }
    if (hasReferenceBedRange && liveRelief->stratifiedContinuumCache &&
        liveRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        expansionMeters =
            std::max(expansionMeters, liveRelief->stratifiedContinuumCache->computeChartBoundsVerticalExpansionMeters(
                                          explorer.east, explorer.up, explorer.south, radiusMeters, minimumChartMeters,
                                          maximumChartMeters, referenceMinimumBedMeters, referenceMaximumBedMeters));
    }
    return expansionMeters;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
