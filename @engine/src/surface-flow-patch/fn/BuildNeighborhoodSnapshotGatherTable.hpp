#pragma once

#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/NeighborhoodSnapshotGatherCell.hpp"
#include "surface-flow-patch/schema/PrecomputedOwnerOverlayCell.hpp"

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Builds or reuses the static bilinear owner-tile gather table for activePatch's neighborhood snapshot grid.
void ensureNeighborhoodSnapshotGatherTable(LocalSurfaceFlowPatch& activePatch, std::uint32_t snapshotSide,
                                           double halfExtentMeters);

[[nodiscard]] inline SampledCellOverlay gatherOverlayFromPrecomputedOwner(
    const PrecomputedOwnerOverlayCell* ownerCells, const NeighborhoodSnapshotGatherCell& gatherCell,
    bool partitionWetElevationAndFlow = true) noexcept {
    const auto& northWest = ownerCells[gatherCell.northWestCellIndex];
    if (gatherCell.singleTap != 0U) {
        return SampledCellOverlay{
            .surfaceElevationMeters = northWest.surfaceElevationMeters,
            .temperatureKelvin = northWest.temperatureKelvin,
            .bulkTemperatureKelvin = northWest.bulkTemperatureKelvin,
            .liquidMassFraction = northWest.liquidMassFraction,
            .mobileDepthMeters = northWest.mobileDepthMeters,
            .accretedBedThicknessMeters = northWest.accretedBedThicknessMeters,
            .breakingFoamFraction = northWest.breakingFoamFraction,
            .surfaceVelocityEastMetersPerSecond = northWest.surfaceVelocityEastMetersPerSecond,
            .surfaceVelocitySouthMetersPerSecond = northWest.surfaceVelocitySouthMetersPerSecond,
            .matteAlbedoRgb = northWest.matteAlbedoRgb,
            .initialWaterMask = northWest.initialWaterMask,
        };
    }
    return blendFourCornerCellOverlays(northWest, ownerCells[gatherCell.northEastCellIndex],
                                       ownerCells[gatherCell.southWestCellIndex],
                                       ownerCells[gatherCell.southEastCellIndex], gatherCell.weightEast,
                                       gatherCell.weightSouth, partitionWetElevationAndFlow);
}

} // namespace derivean::engine::surfaceFlowPatch
