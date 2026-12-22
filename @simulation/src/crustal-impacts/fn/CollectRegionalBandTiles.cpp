#include "crustal-impacts/fn/RegionalImpactCraterInternal.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {

bool tryComputeRegionalFaceTileBox(const RegionalGenerationMaterialEnvelope& envelope, std::uint32_t gridResolution,
                                   RegionalFaceTileBox& tileBoxOut) noexcept {
    if (!envelope.singleHomogeneousTriangle || !envelope.sameCubeFace || gridResolution < 4U) {
        return false;
    }
    const double resolutionDouble = static_cast<double>(gridResolution);
    const std::uint32_t maximumTileIndex = gridResolution - 1U;
    const double boxMinimumScaledU =
        std::clamp(0.5 * (envelope.minimumFaceCoordinateU + 1.0) * resolutionDouble, 0.0, resolutionDouble);
    const double boxMaximumScaledU =
        std::clamp(0.5 * (envelope.maximumFaceCoordinateU + 1.0) * resolutionDouble, 0.0, resolutionDouble);
    const double boxMinimumScaledV =
        std::clamp(0.5 * (envelope.minimumFaceCoordinateV + 1.0) * resolutionDouble, 0.0, resolutionDouble);
    const double boxMaximumScaledV =
        std::clamp(0.5 * (envelope.maximumFaceCoordinateV + 1.0) * resolutionDouble, 0.0, resolutionDouble);
    const std::uint32_t minimumTileX = std::min(static_cast<std::uint32_t>(boxMinimumScaledU), maximumTileIndex);
    const std::uint32_t maximumTileX = std::min(static_cast<std::uint32_t>(boxMaximumScaledU), maximumTileIndex);
    const std::uint32_t minimumTileY = std::min(static_cast<std::uint32_t>(boxMinimumScaledV), maximumTileIndex);
    const std::uint32_t maximumTileY = std::min(static_cast<std::uint32_t>(boxMaximumScaledV), maximumTileIndex);
    if (minimumTileX < 1U || maximumTileX + 1U >= gridResolution || minimumTileY < 1U ||
        maximumTileY + 1U >= gridResolution) {
        return false;
    }
    const std::uint32_t boxWidth = (maximumTileX - minimumTileX) + 3U;
    const std::uint32_t boxHeight = (maximumTileY - minimumTileY) + 3U;
    if (boxWidth * boxHeight > maximumHoistedTileBoxCount) {
        return false;
    }
    tileBoxOut = RegionalFaceTileBox{
        .boxMinimumScaledU = boxMinimumScaledU,
        .boxMaximumScaledU = boxMaximumScaledU,
        .boxMinimumScaledV = boxMinimumScaledV,
        .boxMaximumScaledV = boxMaximumScaledV,
        .minimumTileX = minimumTileX,
        .maximumTileX = maximumTileX,
        .minimumTileY = minimumTileY,
        .maximumTileY = maximumTileY,
    };
    return true;
}

bool collectRegionActiveFluenceBins(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                    const ImpactCraterCatalog& catalog, const RegionalImpactCellCoverage& coverage,
                                    std::uint32_t generationIdentifier, double saturationFluence,
                                    std::uint32_t bandIndex,
                                    std::array<std::uint64_t, maximumRegionActiveFluenceBinCount>& activeFluenceBinsOut,
                                    std::uint32_t& activeFluenceBinCountOut) noexcept {
    activeFluenceBinCountOut = 0U;
    for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
        std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount> cellBins{};
        const std::uint32_t cellBinCount =
            collectOneRingActiveFluenceBins(surfaceGrid, catalog, coverage.uniqueRegionCells[cellSlot],
                                            generationIdentifier, saturationFluence, cellBins, bandIndex);
        for (std::uint32_t binSlot = 0U; binSlot < cellBinCount; ++binSlot) {
            bool present = false;
            for (std::uint32_t existing = 0U; existing < activeFluenceBinCountOut; ++existing) {
                if (activeFluenceBinsOut[existing] == cellBins[binSlot]) {
                    present = true;
                    break;
                }
            }
            if (!present) {
                if (activeFluenceBinCountOut < activeFluenceBinsOut.size()) {
                    activeFluenceBinsOut[activeFluenceBinCountOut++] = cellBins[binSlot];
                } else {
                    return false;
                }
            }
        }
    }
    return true;
}

bool collectRegionBandTiles(const RegionalGenerationMaterialEnvelope& envelope, std::uint32_t gridResolution,
                            const MesoscaleBandTileMetrics& metrics,
                            std::array<CubeSphereTileKey, maximumHoistedFallbackTileCount>& uniqueTilesOut,
                            std::uint32_t& uniqueTileCountOut, RegionalFaceTileBox& paddedTileBoxOut,
                            bool& hasSameFaceTileBoxOut) noexcept {
    uniqueTileCountOut = 0U;
    hasSameFaceTileBoxOut = false;
    RegionalFaceTileBox tileBox{};
    if (tryComputeRegionalFaceTileBox(envelope, gridResolution, tileBox)) {
        hasSameFaceTileBoxOut = true;
        // Pad slightly by 0.02 tiles to strictly enclose floating-point rounding on gnomonic edges.
        const double paddedMinimumU = tileBox.boxMinimumScaledU - 0.02;
        const double paddedMaximumU = tileBox.boxMaximumScaledU + 0.02;
        const double paddedMinimumV = tileBox.boxMinimumScaledV - 0.02;
        const double paddedMaximumV = tileBox.boxMaximumScaledV + 0.02;
        for (std::uint32_t tileY = tileBox.minimumTileY - 1U; tileY <= tileBox.maximumTileY + 1U; ++tileY) {
            const double tileMinimumV = static_cast<double>(tileY);
            double closestDeltaV = 0.0;
            if (paddedMaximumV < tileMinimumV) {
                closestDeltaV = tileMinimumV - paddedMaximumV;
            } else if (paddedMinimumV > tileMinimumV + 1.0) {
                closestDeltaV = paddedMinimumV - (tileMinimumV + 1.0);
            }
            for (std::uint32_t tileX = tileBox.minimumTileX - 1U; tileX <= tileBox.maximumTileX + 1U; ++tileX) {
                const double tileMinimumU = static_cast<double>(tileX);
                double closestDeltaU = 0.0;
                if (paddedMaximumU < tileMinimumU) {
                    closestDeltaU = tileMinimumU - paddedMaximumU;
                } else if (paddedMinimumU > tileMinimumU + 1.0) {
                    closestDeltaU = paddedMinimumU - (tileMinimumU + 1.0);
                }
                if (closestDeltaU * closestDeltaU + closestDeltaV * closestDeltaV <
                    metrics.bandMaximumTileSpanSquared) {
                    uniqueTilesOut[uniqueTileCountOut++] = CubeSphereTileKey{envelope.commonFaceIndex, tileX, tileY};
                }
            }
        }
        paddedTileBoxOut = tileBox;
        paddedTileBoxOut.boxMinimumScaledU = paddedMinimumU;
        paddedTileBoxOut.boxMaximumScaledU = paddedMaximumU;
        paddedTileBoxOut.boxMinimumScaledV = paddedMinimumV;
        paddedTileBoxOut.boxMaximumScaledV = paddedMaximumV;
        return true;
    }

    std::array<CubeSphereTileKey, 9U> localNeighbors{};
    for (std::size_t pointSlot = 0U; pointSlot < envelope.activePointCount; ++pointSlot) {
        const auto tileCoordinate =
            quantizeCubeSphereFaceCoordinate(envelope.faceCoordinates[pointSlot], gridResolution);
        const std::uint32_t neighborCount =
            collectCubeSphereThreeByThreeTiles(tileCoordinate, gridResolution, localNeighbors);
        for (std::uint32_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
            const auto& candidateTile = localNeighbors[neighborSlot];
            bool present = false;
            for (std::uint32_t existing = 0U; existing < uniqueTileCountOut; ++existing) {
                if (uniqueTilesOut[existing] == candidateTile) {
                    present = true;
                    break;
                }
            }
            if (!present) {
                if (uniqueTileCountOut < uniqueTilesOut.size()) {
                    uniqueTilesOut[uniqueTileCountOut++] = candidateTile;
                } else {
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::crustalImpacts::detail
