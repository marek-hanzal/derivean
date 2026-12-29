#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeCorners.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"

#include <algorithm>
#include <array>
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
    auto& regionalCraters = surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
    surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
    surfaceExplorer::prepareChartRegionImpactCraters(planetary, explorer, radiusMeters,
                                                     columnGrid.anchorOriginChartMeters, maximumAnchorChartMeters,
                                                     regionalCraters, &triangleHint, &singleTriangle);
    const auto* singleTrianglePointer = singleTriangle.valid ? &singleTriangle : nullptr;
    const auto* regionalCratersPointer = regionalCraters.valid ? &regionalCraters : nullptr;
    const std::size_t anchorTotal = static_cast<std::size_t>(columnGrid.anchorCountPerSide) *
                                    static_cast<std::size_t>(columnGrid.anchorCountPerSide);
    columnGrid.anchorColumns.resize(anchorTotal);
    const bool hasAmbientOnlyCooling = detail::hasAmbientOnlyUniformShaderCooling(liveRelief);
    const surfaceExplorer::SurfaceRelief anchorAmbientRelief{
        .localFlow = hasAmbientOnlyCooling ? liveRelief->localFlow : nullptr,
        .sourceMatterRevision = liveRelief != nullptr ? liveRelief->sourceMatterRevision : 0U,
    };
    const surfaceExplorer::SurfaceRelief* const anchorReliefPointer =
        hasAmbientOnlyCooling ? &anchorAmbientRelief : nullptr;
    thread_local terrainArchetypes::DirectColumnTriangleCache triangleCache{};
    ++triangleCache.generation;
    for (std::uint32_t anchorZ = 0U; anchorZ < columnGrid.anchorCountPerSide; ++anchorZ) {
        const double chartSouthMeters =
            columnGrid.anchorOriginChartMeters.y + static_cast<double>(anchorZ) * columnGrid.anchorSpacingMeters;
        for (std::uint32_t anchorX = 0U; anchorX < columnGrid.anchorCountPerSide; ++anchorX) {
            const double chartEastMeters =
                columnGrid.anchorOriginChartMeters.x + static_cast<double>(anchorX) * columnGrid.anchorSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(anchorZ) * columnGrid.anchorCountPerSide + anchorX;
            columnGrid.anchorColumns[slot] = sampleVolumetricTerrainColumn(
                explorer, planetary, radiusMeters, {chartEastMeters, chartSouthMeters}, triangleHint,
                columnGrid.voxelSpacingMeters, sculptingLevelOfDetailWeight, singleTrianglePointer,
                regionalCratersPointer, anchorReliefPointer, true, &triangleCache);
            detail::applyUniformAmbientCoolingToAnchorColumn(liveRelief, columnGrid.anchorColumns[slot]);
        }
    }
    const bool hasPlanetaryConsolidatedSeaIce = std::ranges::any_of(columnGrid.anchorColumns, [](const auto& anchor) {
        return anchor.consolidatedSeaIce;
    });
    columnGrid.hasPlanetaryConsolidatedSeaIce = hasPlanetaryConsolidatedSeaIce;
    const detail::VolumetricLiveOverlayFootprintOverlap liveOverlayOverlap =
        detail::detectVolumetricLiveOverlayFootprintOverlap(liveRelief, explorer, radiusMeters,
                                                            columnGrid.anchorOriginChartMeters,
                                                            maximumAnchorChartMeters, hasPlanetaryConsolidatedSeaIce);
    const bool applyLiveWaterFlowOverlay =
        liveOverlayOverlap.touchesLiveWaterDrawdown || liveOverlayOverlap.touchesLiveSeaIceWave;
    const bool applyNonStratifiedLiveOverlays = liveOverlayOverlap.touchesLiveBolideCraters ||
                                                liveOverlayOverlap.touchesLiveSeismicEdits ||
                                                liveOverlayOverlap.touchesLiveMagmaFlow || applyLiveWaterFlowOverlay;
    const bool applyPerCornerLiveOverlays =
        applyNonStratifiedLiveOverlays || liveOverlayOverlap.touchesStratifiedContinuum;
    const auto overlappingStratifiedTiles =
        (liveOverlayOverlap.touchesStratifiedContinuum && liveRelief != nullptr && liveRelief->stratifiedContinuumCache)
            ? liveRelief->stratifiedContinuumCache->collectResidentTilesOverlappingChartBounds(
                  explorer.east, explorer.up, explorer.south, radiusMeters, columnGrid.anchorOriginChartMeters,
                  maximumAnchorChartMeters)
            : std::vector<std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>>{};
    const bool includeDepositedVoxels =
        brickEdgeMeters <= static_cast<std::uint32_t>(surfaceExplorer::smallestSurfaceChunkMeters);
    const std::uint32_t count = columnGrid.cornerCountPerSide;
    columnGrid.cornerColumns.resize(static_cast<std::size_t>(count) * static_cast<std::size_t>(count));
    columnGrid.valid = true;
    constexpr std::uint32_t haloCount = volumetricBrickSampledCornersPerSide + 2U;
    constexpr std::size_t haloTotal = static_cast<std::size_t>(haloCount) * static_cast<std::size_t>(haloCount);
    std::array<double, haloTotal> haloSolidBedElevationMeters{};
    std::array<std::uint8_t, haloTotal> haloModifiedByLiveOverlay{};
    const double horizontalCornerOriginOffsetMeters =
        computeVolumetricHorizontalCornerOriginOffsetMeters(columnGrid.voxelSpacingMeters);
    const auto applyLiveOverlaysAtCornerOffset = [&](int offsetX, int offsetZ, VolumetricTerrainColumnContext& column,
                                                     bool& modifiedOut) noexcept {
        const double chartEastMeters = static_cast<double>(originEastMeters) - horizontalCornerOriginOffsetMeters +
                                       static_cast<double>(offsetX) * columnGrid.voxelSpacingMeters;
        const double chartSouthMeters = static_cast<double>(originSouthMeters) - horizontalCornerOriginOffsetMeters +
                                        static_cast<double>(offsetZ) * columnGrid.voxelSpacingMeters;
        const glm::dvec3 exactDirectionUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
            explorer, {chartEastMeters / radiusMeters, 1.0, chartSouthMeters / radiusMeters}));
        column.surfaceDirectionUnit = exactDirectionUnit;
        column.planetFixedSurfaceMeters = exactDirectionUnit * radiusMeters;
        modifiedOut = applyNonStratifiedLiveOverlays
                          ? detail::applyVolumetricLiveReliefOverlaysToColumn(
                                liveRelief, exactDirectionUnit, columnGrid.voxelSpacingMeters, includeDepositedVoxels,
                                column, &column.dryBedAlbedoRgb, applyLiveWaterFlowOverlay, true)
                          : false;
        if (!overlappingStratifiedTiles.empty()) {
            column.stratifiedContinuumTiles =
                detail::resolveCoveringStratifiedTilesForDirection(overlappingStratifiedTiles, exactDirectionUnit);
        }
    };

    for (std::uint32_t cornerZ = 0U; cornerZ < count; ++cornerZ) {
        const double chartSouthMeters = static_cast<double>(originSouthMeters) - horizontalCornerOriginOffsetMeters +
                                        static_cast<double>(cornerZ) * columnGrid.voxelSpacingMeters;
        for (std::uint32_t cornerX = 0U; cornerX < count; ++cornerX) {
            const double chartEastMeters = static_cast<double>(originEastMeters) - horizontalCornerOriginOffsetMeters +
                                           static_cast<double>(cornerX) * columnGrid.voxelSpacingMeters;
            columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * count + cornerX] =
                interpolateVolumetricTerrainColumn(columnGrid, {chartEastMeters, chartSouthMeters});
        }
    }
    detail::refineCoarseLandArchetypeCornerGrid(explorer, radiusMeters, columnGrid);
    if (applyPerCornerLiveOverlays) {
        for (std::uint32_t cornerZ = 0U; cornerZ < count; ++cornerZ) {
            for (std::uint32_t cornerX = 0U; cornerX < count; ++cornerX) {
                const std::size_t slot = static_cast<std::size_t>(cornerZ) * count + cornerX;
                bool cornerModified = false;
                applyLiveOverlaysAtCornerOffset(static_cast<int>(cornerX), static_cast<int>(cornerZ),
                                                columnGrid.cornerColumns[slot], cornerModified);
                if (applyNonStratifiedLiveOverlays) {
                    const std::size_t haloSlot = static_cast<std::size_t>(cornerZ + 1U) * haloCount + (cornerX + 1U);
                    haloSolidBedElevationMeters[haloSlot] = columnGrid.cornerColumns[slot].solidBedElevationMeters;
                    haloModifiedByLiveOverlay[haloSlot] = cornerModified ? 1U : 0U;
                }
            }
        }
    }

    if (applyNonStratifiedLiveOverlays) {
        // Populate 1-corner outer halo [-1, count] for identical symmetric central-difference slopes across neighbors.
        for (std::uint32_t haloZ = 0U; haloZ < haloCount; ++haloZ) {
            for (std::uint32_t haloX = 0U; haloX < haloCount; ++haloX) {
                if (haloZ > 0U && haloZ <= count && haloX > 0U && haloX <= count) {
                    continue;
                }
                const double chartEastMeters =
                    static_cast<double>(originEastMeters) - horizontalCornerOriginOffsetMeters +
                    static_cast<double>(static_cast<int>(haloX) - 1) * columnGrid.voxelSpacingMeters;
                const double chartSouthMeters =
                    static_cast<double>(originSouthMeters) - horizontalCornerOriginOffsetMeters +
                    static_cast<double>(static_cast<int>(haloZ) - 1) * columnGrid.voxelSpacingMeters;
                VolumetricTerrainColumnContext haloColumn =
                    interpolateVolumetricTerrainColumn(columnGrid, {chartEastMeters, chartSouthMeters});
                bool haloCornerModified = false;
                applyLiveOverlaysAtCornerOffset(static_cast<int>(haloX) - 1, static_cast<int>(haloZ) - 1, haloColumn,
                                                haloCornerModified);
                const std::size_t haloSlot = static_cast<std::size_t>(haloZ) * haloCount + haloX;
                haloSolidBedElevationMeters[haloSlot] = haloColumn.solidBedElevationMeters;
                haloModifiedByLiveOverlay[haloSlot] = haloCornerModified ? 1U : 0U;
            }
        }
        const double symmetricSpanMeters = 2.0 * columnGrid.voxelSpacingMeters;
        for (std::uint32_t cornerZ = 0U; cornerZ < count; ++cornerZ) {
            for (std::uint32_t cornerX = 0U; cornerX < count; ++cornerX) {
                const std::size_t centerHalo = static_cast<std::size_t>(cornerZ + 1U) * haloCount + (cornerX + 1U);
                const bool neighborModified = haloModifiedByLiveOverlay[centerHalo] != 0U ||
                                              haloModifiedByLiveOverlay[centerHalo - 1U] != 0U ||
                                              haloModifiedByLiveOverlay[centerHalo + 1U] != 0U ||
                                              haloModifiedByLiveOverlay[centerHalo - haloCount] != 0U ||
                                              haloModifiedByLiveOverlay[centerHalo + haloCount] != 0U;
                if (!neighborModified) {
                    continue;
                }
                VolumetricTerrainColumnContext& corner =
                    columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * count + cornerX];
                corner.macroGradientEast =
                    (haloSolidBedElevationMeters[centerHalo + 1U] - haloSolidBedElevationMeters[centerHalo - 1U]) /
                    symmetricSpanMeters;
                corner.macroGradientSouth = (haloSolidBedElevationMeters[centerHalo + haloCount] -
                                             haloSolidBedElevationMeters[centerHalo - haloCount]) /
                                            symmetricSpanMeters;
                corner.macroSlopeMagnitude = std::max(corner.macroSlopeMagnitude,
                                                      std::hypot(corner.macroGradientEast, corner.macroGradientSouth));
            }
        }
    }

    prepareVolumetricColumnGridGeologicalStacks(columnGrid, planetary.processFields.sourceColumns
                                                                ? &planetary.processFields.sourceColumns->stratigraphy
                                                                : nullptr);
    detail::updateVolumetricColumnGridActiveEnvelope(columnGrid);
    return columnGrid;
}

VolumetricTerrainElevationRange computeActiveVolumetricBrickElevationRange(
    const VolumetricTerrainColumnGrid& columnGrid) noexcept {
    if (!columnGrid.valid || columnGrid.brickEdgeMeters == 0U ||
        !std::isfinite(columnGrid.minimumEnvelopeElevationMeters) ||
        !std::isfinite(columnGrid.maximumEnvelopeElevationMeters)) {
        return {};
    }
    const auto edgeSigned = static_cast<std::int64_t>(columnGrid.brickEdgeMeters);
    const double edgeDouble = static_cast<double>(columnGrid.brickEdgeMeters);
    const auto minimumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.minimumEnvelopeElevationMeters / edgeDouble));
    const auto maximumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.maximumEnvelopeElevationMeters / edgeDouble));
    const auto activeCount = static_cast<std::uint32_t>(std::max<std::int64_t>(0, maximumSlab - minimumSlab + 1));
    return {
        .minimumBrickOriginElevationMeters = static_cast<std::int32_t>(minimumSlab * edgeSigned),
        .maximumBrickOriginElevationMeters = static_cast<std::int32_t>(maximumSlab * edgeSigned),
        .minimumEnvelopeElevationMeters = columnGrid.minimumEnvelopeElevationMeters,
        .maximumEnvelopeElevationMeters = columnGrid.maximumEnvelopeElevationMeters,
        .activeBrickCount = activeCount,
        .hasActiveBricks = activeCount > 0U,
    };
}

} // namespace derivean::engine::surfaceVolumetricTerrain
