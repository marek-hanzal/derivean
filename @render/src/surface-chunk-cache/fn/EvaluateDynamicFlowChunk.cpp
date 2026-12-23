#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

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

    const auto sampleStaticBase = [&](glm::dvec2 centerCell, bool includeDepositedBolideVoxels, bool elevationOnly,
                                      double& elevationOut, SampledSurfaceCell& cellOut,
                                      DynamicFlowCellTemplate& templateOut) {
        const glm::dvec3 direction =
            computeSurfaceChartDirection(explorer, origin + centerCell * spacingMeters, radiusMeters);
        float blendBaseTemperature = 0.0f;
        float blendBaseMoltenBulkTemperature = 0.0f;
        engine::surfaceExplorer::ImpactCraterOpticalState craterOpticalState{};
        engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
        if (planetary != nullptr) {
            const auto sample =
                samplePlanetarySurfaceWithHint(*planetary, direction, hintTriangleIndex, &elevationOut, nullptr,
                                               activeRegionalCraters, elevationOnly, activeSingleTriangle);
            blendBaseTemperature = sample.surfaceTemperatureKelvin;
            blendBaseMoltenBulkTemperature =
                static_cast<float>(resolvePlanetarySampleMoltenBulkTemperatureKelvin(sample, &localFlow));
            craterOpticalState = sample.impactCraterOptical;
            oceanSurfaceDecomposition = sample.oceanSurfaceDecomposition;
            cellOut = {sample.column, sample.surfaceTemperatureKelvin, sample.matteAlbedoRgb,
                       packSurfaceMatteAlbedoToSafeFloat(sample.matteAlbedoRgb,
                                                         computeSurfaceMaterialLiquidWaterFraction(sample)),
                       makeStratigraphicWallProfile(sample.stratigraphy)};
        } else {
            elevationOut = surfaceVoxelColumnElevationMeters(relief.reference);
            cellOut = {relief.reference, 0.0f, defaultMatteSurfaceAlbedoRgb,
                       packSurfaceMatteAlbedoToSafeFloat(defaultMatteSurfaceAlbedoRgb)};
        }
        if (relief.liveBolideCraters &&
            engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
            float craterTemperatureKelvin = cellOut.surfaceTemperatureKelvin;
            glm::vec3 craterAlbedoRgb = cellOut.matteAlbedoRgb;
            if (engine::surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                    *relief.liveBolideCraters, direction, elevationOut, craterTemperatureKelvin, craterAlbedoRgb,
                    includeDepositedBolideVoxels, &craterOpticalState)) {
                blendBaseTemperature = craterTemperatureKelvin;
                cellOut.column = makeSurfaceVoxelColumn(elevationOut);
                cellOut.surfaceTemperatureKelvin = craterTemperatureKelvin;
                cellOut.matteAlbedoRgb = craterAlbedoRgb;
                cellOut.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(craterAlbedoRgb);
                cellOut.stratigraphy = StratigraphicWallProfile{};
            }
        }
        if (relief.liveSeismicEdits &&
            engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
            float seismicTemperatureKelvin = cellOut.surfaceTemperatureKelvin;
            glm::vec3 seismicAlbedoRgb = cellOut.matteAlbedoRgb;
            if (engine::seismicMechanics::applyLiveSeismicLedgerOverlay(
                    *relief.liveSeismicEdits, direction, elevationOut, seismicTemperatureKelvin, seismicAlbedoRgb,
                    includeDepositedBolideVoxels)) {
                blendBaseTemperature = seismicTemperatureKelvin;
                cellOut.column = makeSurfaceVoxelColumn(elevationOut);
                cellOut.surfaceTemperatureKelvin = seismicTemperatureKelvin;
                cellOut.matteAlbedoRgb = seismicAlbedoRgb;
                cellOut.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(seismicAlbedoRgb);
                cellOut.stratigraphy = StratigraphicWallProfile{};
            }
        }
        templateOut = buildDynamicFlowCellTemplate(localFlow, direction, elevationOut, blendBaseTemperature,
                                                   cellOut.matteAlbedoRgb, baseOutput.hasAnyBlendedCell);
        templateOut.baseMoltenBulkTemperatureKelvin = blendBaseMoltenBulkTemperature;
        templateOut.oceanSurfaceDecomposition = oceanSurfaceDecomposition;
    };

    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t cellIndex = 0U; cellIndex < baseOutput.baseCells.size(); ++cellIndex) {
        const std::size_t column = cellIndex % sideCells;
        const std::size_t row = cellIndex / sideCells;
        double continuousElevation = 0.0;
        sampleStaticBase(glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5, true, false,
                         continuousElevation, baseOutput.baseCells[cellIndex], baseOutput.interiorTemplates[cellIndex]);
    }
    for (std::size_t row = 0U; row < heightfieldVerticesPerSide; ++row) {
        for (std::size_t column = 0U; column < heightfieldVerticesPerSide; ++column) {
            const std::size_t cornerIndex = row * heightfieldVerticesPerSide + column;
            double continuousElevation = 0.0;
            SampledSurfaceCell unusedCornerCell{};
            sampleStaticBase(glm::dvec2{static_cast<double>(column), static_cast<double>(row)}, false, true,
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
            sampleStaticBase(center, true, false, continuousElevation, borderEntry.baseCell, borderEntry.flowTemplate);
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
                                  double radiusMeters) {
    if (base.isContinuousHeightfield && !base.continuousHeightfieldTemplates.empty()) {
        bakeDynamicContinuousHeightfieldFromBase(output, base, localFlow);
        return;
    }
    if (planetary != nullptr && base.chunk.z >= continuousHeightfieldMinimumChunkMeters) {
        bakeContinuousHeightfieldChunk(output, base.chunk, invalidDelaunayTriangleHint, relief, *planetary, explorer,
                                       radiusMeters, true);
        return;
    }

    PackedAlbedoCache albedoCache{};
    SampledChunkCells cells{};
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        cells[cellIndex] = evaluateDynamicFlowCell(localFlow, base.interiorTemplates[cellIndex],
                                                   base.baseCells[cellIndex], albedoCache);
    }

    const auto edgeFlags = static_cast<unsigned>(base.chunk.w);
    const bool bordersContinuousHeightfield =
        planetary != nullptr && base.chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    std::size_t borderCursor = 0U;
    const auto borderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield, [&](const SurfaceBorderSideDescriptor&, int, int) {
            const auto& borderTemplate = base.borderTemplates[borderCursor++];
            return evaluateDynamicFlowCell(localFlow, borderTemplate.flowTemplate, borderTemplate.baseCell,
                                           albedoCache);
        });

    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = base.chunk.z / static_cast<float>(cellsPerSide);
    constexpr std::size_t cornerCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    for (std::size_t cornerIndex = 0U; cornerIndex < cornerCount; ++cornerIndex) {
        continuousGrid.cornerElevationsMeters[cornerIndex] =
            evaluateDynamicFlowCornerElevationMeters(localFlow, base.cornerTemplates[cornerIndex]);
    }

    bakeSampledSurfaceChunk(output, base.chunk, cells, borderLines, radiusMeters, {}, &continuousGrid);
    if (bordersContinuousHeightfield) {
        std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(output.wallWords, base.chunk, descriptor, &cells, nullptr, relief,
                                           *planetary, explorer, radiusMeters, true, hintTriangleIndex,
                                           &continuousGrid);
            }
        }
        updateEstimatedSurfaceChunkBytes(output);
    }
}

} // namespace derivean::render::world
