#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::engine::surfaceVolumetricTerrain {

// Revision tuple invalidating cached 3D volumetric terrain bricks when planet matter, crustal relief, chart frame
// reanchoring, or live surface overlays (bolide craters, deposited voxels, seismic edits, or magma flows) change.
struct VolumetricTerrainCacheRevision {
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint64_t chartReanchorEpoch = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t liveBolideLedgerRevision = 0U;
    std::uint64_t liveBolideThermalBucketRevision = 0U;
    std::uint64_t liveSeismicLedgerRevision = 0U;
    std::uint64_t liveSeismicThermalBucketRevision = 0U;
    std::uint64_t localFlowPatchRevision = 0U;

    [[nodiscard]] bool matchesBasePlanetaryRevision(const VolumetricTerrainCacheRevision& other) const noexcept {
        return sourceMatterRevision == other.sourceMatterRevision &&
               sourceCrustalSurfaceRevision == other.sourceCrustalSurfaceRevision &&
               chartReanchorEpoch == other.chartReanchorEpoch && reliefBaseRevision == other.reliefBaseRevision &&
               sourceRunIdentity == other.sourceRunIdentity;
    }

    [[nodiscard]] friend bool operator==(const VolumetricTerrainCacheRevision&,
                                         const VolumetricTerrainCacheRevision&) noexcept = default;
};

// Builds the canonical volumetric cache revision from authoritative planetary relief and active live overlays.
// Oscillating liquid-water wave ticks are excluded because Pass-2 water and companion water collision handle them
// independently without invalidating static 3D rock bricks.
[[nodiscard]] inline VolumetricTerrainCacheRevision buildVolumetricTerrainCacheRevision(
    const surfaceExplorer::SurfaceRelief& relief, std::uint64_t chartReanchorEpoch) noexcept {
    const std::uint64_t planetaryMatterRevision =
        relief.planetaryCells ? relief.planetaryCells->sourceMatterRevision : 0U;
    const std::uint64_t planetaryRunIdentity = relief.planetaryCells ? relief.planetaryCells->sourceRunIdentity : 0U;
    VolumetricTerrainCacheRevision revision{
        .sourceMatterRevision = std::max(relief.sourceMatterRevision, planetaryMatterRevision),
        .sourceCrustalSurfaceRevision =
            relief.planetaryCells ? relief.planetaryCells->sourceCrustalSurfaceRevision : 0U,
        .chartReanchorEpoch = chartReanchorEpoch,
        .reliefBaseRevision = relief.baseRevision,
        .sourceRunIdentity = relief.sourceRunIdentity != 0U ? relief.sourceRunIdentity : planetaryRunIdentity,
    };
    if (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        revision.liveBolideLedgerRevision = std::max<std::uint64_t>(relief.liveBolideCraters->ledgerRevision, 1U);
        revision.liveBolideThermalBucketRevision = relief.liveBolideCraters->thermalBucketRevision;
    }
    if (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        revision.liveSeismicLedgerRevision = std::max<std::uint64_t>(relief.liveSeismicEdits->ledgerRevision, 1U);
        revision.liveSeismicThermalBucketRevision = relief.liveSeismicEdits->thermalBucketRevision;
    }
    if (relief.localFlow && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        !relief.localFlow->ambientOnly && relief.localFlow->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
        revision.localFlowPatchRevision = std::max<std::uint64_t>(relief.localFlow->patchRevision, 1U);
    }
    return revision;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
