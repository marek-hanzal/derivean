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
    const PrecomputedOwnerOverlayCell* ownerCells, const NeighborhoodSnapshotGatherCell& gatherCell) noexcept {
    const auto& northWest = ownerCells[gatherCell.northWestCellIndex];
    if (gatherCell.singleTap != 0U) {
        return SampledCellOverlay{
            .surfaceElevationMeters = northWest.surfaceElevationMeters,
            .temperatureKelvin = northWest.temperatureKelvin,
            .bulkTemperatureKelvin = northWest.bulkTemperatureKelvin,
            .liquidMassFraction = northWest.liquidMassFraction,
            .mobileDepthMeters = northWest.mobileDepthMeters,
            .accretedBedThicknessMeters = northWest.accretedBedThicknessMeters,
            .matteAlbedoRgb = northWest.matteAlbedoRgb,
            .initialWaterMask = northWest.initialWaterMask,
        };
    }
    const auto& northEast = ownerCells[gatherCell.northEastCellIndex];
    const auto& southWest = ownerCells[gatherCell.southWestCellIndex];
    const auto& southEast = ownerCells[gatherCell.southEastCellIndex];
    const double weightEast = gatherCell.weightEast;
    const double weightSouth = gatherCell.weightSouth;
    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    return SampledCellOverlay{
        .surfaceElevationMeters =
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::surfaceElevationMeters),
        .temperatureKelvin = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::temperatureKelvin)),
        .bulkTemperatureKelvin = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::bulkTemperatureKelvin)),
        .liquidMassFraction = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::liquidMassFraction)),
        .mobileDepthMeters = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::mobileDepthMeters)),
        .accretedBedThicknessMeters = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &PrecomputedOwnerOverlayCell::accretedBedThicknessMeters)),
        .matteAlbedoRgb = static_cast<float>(weightNorthWest) * northWest.matteAlbedoRgb +
                          static_cast<float>(weightNorthEast) * northEast.matteAlbedoRgb +
                          static_cast<float>(weightSouthWest) * southWest.matteAlbedoRgb +
                          static_cast<float>(weightSouthEast) * southEast.matteAlbedoRgb,
        .initialWaterMask = static_cast<std::uint8_t>(northWest.initialWaterMask | northEast.initialWaterMask |
                                                      southWest.initialWaterMask | southEast.initialWaterMask),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
