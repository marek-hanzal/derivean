#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricRegionalCoupling.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

VolumetricTerrainColumnGrid sampleVolumetricTerrainColumnGrid(const surfaceExplorer::SurfaceExplorer& explorer,
                                                              const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                              double radiusMeters, std::int32_t originEastMeters,
                                                              std::int32_t originSouthMeters,
                                                              std::uint32_t brickEdgeMeters,
                                                              const surfaceExplorer::SurfaceRelief* liveRelief) {
    VolumetricTerrainColumnGrid columnGrid{};
    if (!planetary.grid || !(radiusMeters > 0.0) || brickEdgeMeters == 0U) {
        return columnGrid;
    }

    const double sculptingLevelOfDetailWeight = computeVolumetricLevelOfDetailSculptingWeight(brickEdgeMeters);
    columnGrid.originEastMeters = originEastMeters;
    columnGrid.originSouthMeters = originSouthMeters;
    columnGrid.brickEdgeMeters = brickEdgeMeters;
    columnGrid.voxelSpacingMeters =
        static_cast<double>(brickEdgeMeters) / static_cast<double>(volumetricBrickCellsPerSide);
    columnGrid.anchorSpacingMeters =
        columnGrid.voxelSpacingMeters * static_cast<double>(volumetricColumnAnchorStrideVoxels);
    columnGrid.anchorCountPerSide = volumetricColumnAnchorCountPerSide;
    columnGrid.cornerCountPerSide = volumetricBrickSampledCornersPerSide;
    columnGrid.sculptingLevelOfDetailWeight = sculptingLevelOfDetailWeight;
    columnGrid.chartEastUnit = explorer.east;
    columnGrid.chartSouthUnit = explorer.south;

    const double borderExtentMeters =
        static_cast<double>(volumetricColumnAnchorBorderRings) * columnGrid.anchorSpacingMeters;
    columnGrid.anchorOriginChartMeters = glm::dvec2{static_cast<double>(originEastMeters) - borderExtentMeters,
                                                    static_cast<double>(originSouthMeters) - borderExtentMeters};
    const glm::dvec2 maximumAnchorChartMeters =
        columnGrid.anchorOriginChartMeters +
        glm::dvec2{static_cast<double>(columnGrid.anchorCountPerSide - 1U) * columnGrid.anchorSpacingMeters};

    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    simulation::crustalImpacts::RegionalImpactCraterSet regionalCraters{};
    surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
    surfaceExplorer::prepareChartRegionImpactCraters(planetary, explorer, radiusMeters,
                                                     columnGrid.anchorOriginChartMeters, maximumAnchorChartMeters,
                                                     regionalCraters, &triangleHint, &singleTriangle);
    const auto* singleTrianglePointer = singleTriangle.valid ? &singleTriangle : nullptr;
    const auto* regionalCratersPointer = regionalCraters.valid ? &regionalCraters : nullptr;

    const std::size_t anchorTotal = static_cast<std::size_t>(columnGrid.anchorCountPerSide) *
                                    static_cast<std::size_t>(columnGrid.anchorCountPerSide);
    columnGrid.anchorColumns.resize(anchorTotal);
    for (std::uint32_t anchorZ = 0U; anchorZ < columnGrid.anchorCountPerSide; ++anchorZ) {
        const double chartSouthMeters =
            columnGrid.anchorOriginChartMeters.y + static_cast<double>(anchorZ) * columnGrid.anchorSpacingMeters;
        for (std::uint32_t anchorX = 0U; anchorX < columnGrid.anchorCountPerSide; ++anchorX) {
            const double chartEastMeters =
                columnGrid.anchorOriginChartMeters.x + static_cast<double>(anchorX) * columnGrid.anchorSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(anchorZ) * columnGrid.anchorCountPerSide + anchorX;
            columnGrid.anchorColumns[slot] =
                sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters, {chartEastMeters, chartSouthMeters},
                                              triangleHint, columnGrid.voxelSpacingMeters, sculptingLevelOfDetailWeight,
                                              singleTrianglePointer, regionalCratersPointer);
        }
    }

    bool hasPlanetaryConsolidatedSeaIce = false;
    for (const VolumetricTerrainColumnContext& anchor : columnGrid.anchorColumns) {
        if (anchor.consolidatedSeaIce) {
            hasPlanetaryConsolidatedSeaIce = true;
            break;
        }
    }
    columnGrid.hasPlanetaryConsolidatedSeaIce = hasPlanetaryConsolidatedSeaIce;

    const detail::VolumetricLiveOverlayFootprintOverlap liveOverlayOverlap =
        detail::detectVolumetricLiveOverlayFootprintOverlap(liveRelief, explorer, radiusMeters,
                                                            columnGrid.anchorOriginChartMeters,
                                                            maximumAnchorChartMeters, hasPlanetaryConsolidatedSeaIce);
    const bool applyLiveWaterFlowOverlay =
        liveOverlayOverlap.touchesLiveWaterDrawdown || liveOverlayOverlap.touchesLiveSeaIceWave;
    const bool applyPerCornerLiveOverlays = liveOverlayOverlap.anyActive();
    const bool includeDepositedVoxels =
        brickEdgeMeters <= static_cast<std::uint32_t>(surfaceExplorer::smallestSurfaceChunkMeters);

    const std::size_t cornerTotal = static_cast<std::size_t>(columnGrid.cornerCountPerSide) *
                                    static_cast<std::size_t>(columnGrid.cornerCountPerSide);
    columnGrid.cornerColumns.resize(cornerTotal);
    columnGrid.valid = true;

    const std::uint32_t count = columnGrid.cornerCountPerSide;
    const std::uint32_t haloCount = count + 2U;
    std::vector<double> haloSolidBedElevationMeters;
    std::vector<std::uint8_t> haloModifiedByLiveOverlay;
    if (applyPerCornerLiveOverlays) {
        const std::size_t haloTotal = static_cast<std::size_t>(haloCount) * static_cast<std::size_t>(haloCount);
        haloSolidBedElevationMeters.assign(haloTotal, 0.0);
        haloModifiedByLiveOverlay.assign(haloTotal, 0U);
    }

    const double apronOffsetMeters = static_cast<double>(volumetricBrickApronCells) * columnGrid.voxelSpacingMeters;
    const auto evaluateLiveOverlayCornerAtOffset = [&](int offsetX, int offsetZ, bool& modifiedOut) noexcept {
        const double chartEastMeters = static_cast<double>(originEastMeters) - apronOffsetMeters +
                                       static_cast<double>(offsetX) * columnGrid.voxelSpacingMeters;
        const double chartSouthMeters = static_cast<double>(originSouthMeters) - apronOffsetMeters +
                                        static_cast<double>(offsetZ) * columnGrid.voxelSpacingMeters;
        VolumetricTerrainColumnContext interpolated =
            interpolateVolumetricTerrainColumn(columnGrid, {chartEastMeters, chartSouthMeters});
        const glm::dvec3 exactDirectionUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
            explorer, {chartEastMeters / radiusMeters, 1.0, chartSouthMeters / radiusMeters}));
        interpolated.surfaceDirectionUnit = exactDirectionUnit;
        interpolated.planetFixedSurfaceMeters = exactDirectionUnit * radiusMeters;
        modifiedOut = detail::applyVolumetricLiveReliefOverlaysToColumn(
            liveRelief, exactDirectionUnit, columnGrid.voxelSpacingMeters, includeDepositedVoxels, interpolated,
            &interpolated.dryBedAlbedoRgb, applyLiveWaterFlowOverlay, true);
        return interpolated;
    };

    for (std::uint32_t cornerZ = 0U; cornerZ < count; ++cornerZ) {
        const double chartSouthMeters = static_cast<double>(originSouthMeters) - apronOffsetMeters +
                                        static_cast<double>(cornerZ) * columnGrid.voxelSpacingMeters;
        for (std::uint32_t cornerX = 0U; cornerX < count; ++cornerX) {
            const double chartEastMeters = static_cast<double>(originEastMeters) - apronOffsetMeters +
                                           static_cast<double>(cornerX) * columnGrid.voxelSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * count + cornerX;
            if (applyPerCornerLiveOverlays) {
                bool cornerModified = false;
                VolumetricTerrainColumnContext interpolated = evaluateLiveOverlayCornerAtOffset(
                    static_cast<int>(cornerX), static_cast<int>(cornerZ), cornerModified);
                const std::size_t haloSlot = static_cast<std::size_t>(cornerZ + 1U) * haloCount + (cornerX + 1U);
                haloSolidBedElevationMeters[haloSlot] = interpolated.solidBedElevationMeters;
                haloModifiedByLiveOverlay[haloSlot] = cornerModified ? 1U : 0U;
                columnGrid.cornerColumns[slot] = interpolated;
            } else {
                columnGrid.cornerColumns[slot] =
                    interpolateVolumetricTerrainColumn(columnGrid, {chartEastMeters, chartSouthMeters});
            }
        }
    }

    if (applyPerCornerLiveOverlays) {
        // Populate the 1-corner outer halo [-1, count] so every ghost-apron corner in [0, count - 1] evaluates the
        // exact same symmetric 2*spacing central-difference stencil across neighboring bricks (zero brick-seam gap).
        for (std::uint32_t haloZ = 0U; haloZ < haloCount; ++haloZ) {
            for (std::uint32_t haloX = 0U; haloX < haloCount; ++haloX) {
                if (haloZ > 0U && haloZ <= count && haloX > 0U && haloX <= count) {
                    continue;
                }
                bool haloCornerModified = false;
                const VolumetricTerrainColumnContext haloColumn = evaluateLiveOverlayCornerAtOffset(
                    static_cast<int>(haloX) - 1, static_cast<int>(haloZ) - 1, haloCornerModified);
                const std::size_t haloSlot = static_cast<std::size_t>(haloZ) * haloCount + haloX;
                haloSolidBedElevationMeters[haloSlot] = haloColumn.solidBedElevationMeters;
                haloModifiedByLiveOverlay[haloSlot] = haloCornerModified ? 1U : 0U;
            }
        }
        const double symmetricSpanMeters = 2.0 * columnGrid.voxelSpacingMeters;
        for (std::uint32_t cornerZ = 0U; cornerZ < count; ++cornerZ) {
            const std::uint32_t haloZ = cornerZ + 1U;
            for (std::uint32_t cornerX = 0U; cornerX < count; ++cornerX) {
                const std::uint32_t haloX = cornerX + 1U;
                const std::size_t centerHalo = static_cast<std::size_t>(haloZ) * haloCount + haloX;
                const std::size_t westHalo = centerHalo - 1U;
                const std::size_t eastHalo = centerHalo + 1U;
                const std::size_t northHalo = centerHalo - haloCount;
                const std::size_t southHalo = centerHalo + haloCount;
                if (haloModifiedByLiveOverlay[centerHalo] == 0U && haloModifiedByLiveOverlay[westHalo] == 0U &&
                    haloModifiedByLiveOverlay[eastHalo] == 0U && haloModifiedByLiveOverlay[northHalo] == 0U &&
                    haloModifiedByLiveOverlay[southHalo] == 0U) {
                    continue;
                }
                VolumetricTerrainColumnContext& corner =
                    columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * count + cornerX];
                corner.macroGradientEast =
                    (haloSolidBedElevationMeters[eastHalo] - haloSolidBedElevationMeters[westHalo]) /
                    symmetricSpanMeters;
                corner.macroGradientSouth =
                    (haloSolidBedElevationMeters[southHalo] - haloSolidBedElevationMeters[northHalo]) /
                    symmetricSpanMeters;
                corner.macroSlopeMagnitude = std::max(corner.macroSlopeMagnitude,
                                                      std::hypot(corner.macroGradientEast, corner.macroGradientSouth));
            }
        }
    }

    for (const VolumetricTerrainColumnContext& corner : columnGrid.cornerColumns) {
        columnGrid.minimumSolidBedElevationMeters =
            std::min(columnGrid.minimumSolidBedElevationMeters, corner.solidBedElevationMeters);
        columnGrid.maximumSolidBedElevationMeters =
            std::max(columnGrid.maximumSolidBedElevationMeters, corner.solidBedElevationMeters);
        const detail::VolumetricColumnVerticalExtents extents =
            detail::computeVolumetricColumnVerticalExtentsMeters(corner);
        columnGrid.minimumEnvelopeElevationMeters = std::min(columnGrid.minimumEnvelopeElevationMeters,
                                                             corner.solidBedElevationMeters - extents.undercutMeters);
        columnGrid.maximumEnvelopeElevationMeters =
            std::max(columnGrid.maximumEnvelopeElevationMeters,
                     corner.solidBedElevationMeters + extents.overhangAndCryosphereMeters);
    }
    return columnGrid;
}

VolumetricTerrainElevationRange computeActiveVolumetricBrickElevationRange(
    const VolumetricTerrainColumnGrid& columnGrid) noexcept {
    VolumetricTerrainElevationRange range{};
    if (!columnGrid.valid || columnGrid.brickEdgeMeters == 0U ||
        !std::isfinite(columnGrid.minimumEnvelopeElevationMeters) ||
        !std::isfinite(columnGrid.maximumEnvelopeElevationMeters)) {
        return range;
    }
    const auto edgeSigned = static_cast<std::int64_t>(columnGrid.brickEdgeMeters);
    const double edgeDouble = static_cast<double>(columnGrid.brickEdgeMeters);
    const auto minimumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.minimumEnvelopeElevationMeters / edgeDouble));
    const auto maximumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.maximumEnvelopeElevationMeters / edgeDouble));
    range.minimumBrickOriginElevationMeters = static_cast<std::int32_t>(minimumSlab * edgeSigned);
    range.maximumBrickOriginElevationMeters = static_cast<std::int32_t>(maximumSlab * edgeSigned);
    range.minimumEnvelopeElevationMeters = columnGrid.minimumEnvelopeElevationMeters;
    range.maximumEnvelopeElevationMeters = columnGrid.maximumEnvelopeElevationMeters;
    range.activeBrickCount = static_cast<std::uint32_t>(std::max<std::int64_t>(0, maximumSlab - minimumSlab + 1));
    range.hasActiveBricks = range.activeBrickCount > 0U;
    return range;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
