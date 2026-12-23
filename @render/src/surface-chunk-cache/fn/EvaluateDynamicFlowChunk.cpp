#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/SampleDynamicChunkBaseCell.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

void buildDynamicChunkBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk, const SurfaceRelief& relief,
                           const PlanetarySurfaceRelief* planetary, const LocalSurfaceFlowSnapshot& localFlow,
                           const SurfaceExplorer& explorer, double radiusMeters) {
    baseOutput.chunk = chunk;
    baseOutput.borderTemplates.clear();
    baseOutput.continuousHeightfieldTemplates.clear();
    baseOutput.isContinuousHeightfield = planetary != nullptr && chunk.z >= continuousHeightfieldMinimumChunkMeters;
    baseOutput.hasAnyBlendedCell = false;
    if (baseOutput.isContinuousHeightfield) {
        baseOutput.hasAnyBlendedCell = continuousHeightfieldChunkOverlapsFlow(chunk, localFlow, explorer, radiusMeters);
        if (baseOutput.hasAnyBlendedCell && canCacheDynamicContinuousHeightfield(relief, planetary, localFlow, chunk)) {
            buildDynamicContinuousHeightfieldBase(baseOutput, chunk, *planetary, localFlow, explorer, radiusMeters);
        }
        return;
    }

    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    regionalImpactCraters.valid = false;
    SingleDelaunayTriangleRegion singleTriangleRegion{};
    if (planetary != nullptr) {
        const double borderPaddingMeters = 2.0 * spacingMeters;
        prepareChartRegionImpactCraters(*planetary, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
                                        origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters},
                                        regionalImpactCraters, &hintTriangleIndex, &singleTriangleRegion);
    }
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        singleTriangleRegion.valid ? &singleTriangleRegion : nullptr;

    const auto sampleBase = [&](glm::dvec2 centerCell, bool includeDepositedBolideVoxels, bool elevationOnly,
                                double& elevationOut, SampledSurfaceCell& cellOut,
                                DynamicFlowCellTemplate& templateOut) noexcept {
        sampleDynamicChunkBaseCell(relief, planetary, localFlow, explorer, radiusMeters, origin, spacingMeters,
                                   centerCell, includeDepositedBolideVoxels, elevationOnly, hintTriangleIndex,
                                   activeRegionalCraters, activeSingleTriangle, baseOutput.hasAnyBlendedCell,
                                   elevationOut, cellOut, templateOut);
    };

    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t cellIndex = 0U; cellIndex < baseOutput.baseCells.size(); ++cellIndex) {
        const std::size_t column = cellIndex % sideCells;
        const std::size_t row = cellIndex / sideCells;
        double continuousElevation = 0.0;
        sampleBase(glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5, true, false,
                   continuousElevation, baseOutput.baseCells[cellIndex], baseOutput.interiorTemplates[cellIndex]);
    }
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const std::size_t cornerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            double continuousElevation = 0.0;
            SampledSurfaceCell unusedCornerCell{};
            sampleBase(glm::dvec2{static_cast<double>(gridColumn), static_cast<double>(gridRow)}, false, true,
                       continuousElevation, unusedCornerCell, baseOutput.cornerTemplates[cornerIndex]);
        }
    }

    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const bool bordersContinuousHeightfield =
        planetary != nullptr && chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    for (const auto& descriptor : surfaceBorderSideDescriptors) {
        const bool coarseNeighbor = (edgeFlags & descriptor.sideBit) != 0U;
        if (!surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) ||
            (coarseNeighbor && bordersContinuousHeightfield)) {
            continue;
        }
        const int width = coarseNeighbor ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += width) {
            const glm::ivec2 corner = descriptor.startVertex + offset * descriptor.tangentDirection;
            const glm::dvec2 center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(descriptor.tangentDirection +
                                                                                      descriptor.outwardDirection);
            DynamicFlowBorderTemplate borderEntry{};
            double continuousElevation = 0.0;
            sampleBase(center, true, false, continuousElevation, borderEntry.baseCell, borderEntry.flowTemplate);
            baseOutput.borderTemplates.push_back(borderEntry);
        }
    }
    refreshDynamicChunkBaseWaterBounds(baseOutput, localFlow.gridSideCells);
}

void reprojectDynamicChunkBaseForFlowAnchor(CachedDynamicChunkBase& baseInOut,
                                            const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                            double radiusMeters) noexcept {
    if (baseInOut.isContinuousHeightfield) {
        if (!baseInOut.continuousHeightfieldTemplates.empty()) {
            reprojectDynamicContinuousHeightfieldBase(baseInOut, localFlow);
            return;
        }
        baseInOut.hasAnyBlendedCell =
            continuousHeightfieldChunkOverlapsFlow(baseInOut.chunk, localFlow, explorer, radiusMeters);
        baseInOut.hasPatchCellBounds = false;
        return;
    }
    baseInOut.hasAnyBlendedCell = false;
    for (auto& interiorTemplate : baseInOut.interiorTemplates) {
        projectDynamicFlowCellTemplateOntoLocalFlow(localFlow, interiorTemplate, baseInOut.hasAnyBlendedCell);
    }
    for (auto& cornerTemplate : baseInOut.cornerTemplates) {
        projectDynamicFlowCellTemplateOntoLocalFlow(localFlow, cornerTemplate, baseInOut.hasAnyBlendedCell);
    }
    for (auto& borderEntry : baseInOut.borderTemplates) {
        projectDynamicFlowCellTemplateOntoLocalFlow(localFlow, borderEntry.flowTemplate, baseInOut.hasAnyBlendedCell);
    }
    refreshDynamicChunkBaseWaterBounds(baseInOut, localFlow.gridSideCells);
}

void bakeDynamicFlowChunkFromBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                  const SurfaceRelief& relief, const PlanetarySurfaceRelief* planetary,
                                  const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                  double radiusMeters, bool hasActiveWater) {
    const bool separateTranslucentWater = hasActiveWater && localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                          base.chunk.z <= maximumTranslucentWaterChunkMeters;
    if (base.isContinuousHeightfield && !base.continuousHeightfieldTemplates.empty()) {
        bakeDynamicContinuousHeightfieldFromBase(output, base, localFlow, hasActiveWater, planetary, &explorer,
                                                 radiusMeters);
        return;
    }
    if (planetary != nullptr && base.chunk.z >= continuousHeightfieldMinimumChunkMeters) {
        bakeContinuousHeightfieldChunk(output, base.chunk, invalidDelaunayTriangleHint, relief, *planetary, explorer,
                                       radiusMeters, true, nullptr, separateTranslucentWater);
        return;
    }

    PackedAlbedoCache albedoCache{};
    SampledChunkCells cells{};
    thread_local TranslucentWaterChunkGrid waterGrid{};
    bool initializedWaterGrid = false;
    const auto ensureWaterGrid = [&]() noexcept {
        if (!initializedWaterGrid) {
            waterGrid = {};
            initializedWaterGrid = true;
        }
    };
    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    const auto evaluateCellForPass = [&](const DynamicFlowCellTemplate& flowTemplate,
                                         const SampledSurfaceCell& baseCell,
                                         TranslucentWaterSample* waterSampleOut = nullptr) {
        if (!separateTranslucentWater) {
            return evaluateDynamicFlowCell(localFlow, flowTemplate, baseCell, albedoCache);
        }
        double continuousElevationMeters = flowTemplate.baseElevationMeters;
        TranslucentWaterSample waterSample{};
        // Pass 1 renders solid seabed & floating sea-ice keels while Pass 2 renders liquid waves from the 19x19
        // corner grid, so open liquid water interior/border cells skip redundant dispersive wave evaluations here.
        const SampledSurfaceCell evaluated = evaluateDynamicFlowCell(localFlow, flowTemplate, baseCell, albedoCache,
                                                                     &continuousElevationMeters, &waterSample, true);
        if (waterSampleOut != nullptr) {
            *waterSampleOut = waterSample;
        }
        return resolveOpaquePassSolidCellForTranslucentWater(evaluated, continuousElevationMeters, waterSample, true);
    };
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        TranslucentWaterSample cellWaterSample{};
        cells[cellIndex] = evaluateCellForPass(base.interiorTemplates[cellIndex], base.baseCells[cellIndex],
                                               separateTranslucentWater ? &cellWaterSample : nullptr);
        if (separateTranslucentWater && cellWaterSample.hasWater) {
            ensureWaterGrid();
            recordTranslucentWaterInteriorCellPresence(waterGrid, cellIndex / sideCells, cellIndex % sideCells,
                                                       cellWaterSample);
        }
    }

    const auto edgeFlags = static_cast<unsigned>(base.chunk.w);
    const bool bordersContinuousHeightfield =
        planetary != nullptr && base.chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    std::size_t borderCursor = 0U;
    const auto borderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield, [&](const SurfaceBorderSideDescriptor&, int, int) {
            const auto& borderTemplate = base.borderTemplates[borderCursor++];
            return evaluateCellForPass(borderTemplate.flowTemplate, borderTemplate.baseCell);
        });

    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = base.chunk.z / static_cast<float>(cellsPerSide);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const bool interiorRow = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const bool interiorVertex = interiorRow && paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            const std::size_t cornerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            if (separateTranslucentWater) {
                TranslucentWaterSample cornerWaterSample{};
                const float rawElevationMeters = evaluateDynamicFlowCornerElevationMeters(
                    localFlow, base.cornerTemplates[cornerIndex], &cornerWaterSample, interiorVertex);
                if (cornerWaterSample.hasWater || cornerWaterSample.hasNearbyWaterSurface) {
                    ensureWaterGrid();
                    recordTranslucentWaterGridSample(waterGrid, paddedRow, paddedColumn, cornerWaterSample);
                }
                continuousGrid.cornerElevationsMeters[cornerIndex] =
                    static_cast<float>(resolveMixedChunkOpaqueCornerElevationMeters(
                        static_cast<double>(rawElevationMeters), cornerWaterSample));
            } else {
                continuousGrid.cornerElevationsMeters[cornerIndex] =
                    evaluateDynamicFlowCornerElevationMeters(localFlow, base.cornerTemplates[cornerIndex]);
            }
        }
    }

    if (initializedWaterGrid) {
        lowerSeaIceBoundaryMixedChunkCorners(continuousGrid, waterGrid);
        bakeSampledSurfaceChunk(output, base.chunk, cells, borderLines, radiusMeters, {}, &continuousGrid);
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, base.chunk, waterGrid);
    } else {
        bakeSampledSurfaceChunk(output, base.chunk, cells, borderLines, radiusMeters, {}, &continuousGrid);
    }
    if (bordersContinuousHeightfield) {
        std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(output.wallWords, base.chunk, descriptor, &cells, nullptr, relief,
                                           *planetary, explorer, radiusMeters, true, hintTriangleIndex,
                                           &continuousGrid);
            }
        }
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
