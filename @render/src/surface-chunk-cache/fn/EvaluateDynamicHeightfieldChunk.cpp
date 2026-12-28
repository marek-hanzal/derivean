#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "regional-surface-geometry/fn/SampleSurfaceChunkGeologicalStructure.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeDynamicWaterFromStaticBase.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildDynamicWaterStaticBase.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowPassHelpers.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicMagmaHeightfield.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] bool isActiveHeightfieldPaddedVertex(std::size_t paddedRow, std::size_t paddedColumn,
                                                   bool& interiorRowOut, bool& interiorColumnOut) noexcept {
    const int gridRow = static_cast<int>(paddedRow) - 1, gridColumn = static_cast<int>(paddedColumn) - 1;
    interiorRowOut = gridRow >= 0 && gridRow <= cellsPerSide;
    interiorColumnOut = gridColumn >= 0 && gridColumn <= cellsPerSide;
    return interiorRowOut || interiorColumnOut;
}

} // namespace

bool continuousHeightfieldChunkOverlapsFlow(glm::vec4 chunk, const LocalSurfaceFlowSnapshot& localFlow,
                                            const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const double westMeters = static_cast<double>(chunk.x), northMeters = static_cast<double>(chunk.y);
    const double edgeMeters = static_cast<double>(chunk.z);
    return chartBoundsOverlapLocalSurfaceFlow(
        localFlow, explorer, radiusMeters, {westMeters - spacingMeters, northMeters - spacingMeters},
        {westMeters + edgeMeters + spacingMeters, northMeters + edgeMeters + spacingMeters});
}

bool canCacheDynamicContinuousHeightfield(const SurfaceRelief& relief, const PlanetarySurfaceRelief* planetary,
                                          const LocalSurfaceFlowSnapshot& localFlow, glm::vec4 /*chunk*/,
                                          const SurfaceExplorer& /*explorer*/, double /*radiusMeters*/) noexcept {
    if (engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) ||
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        return false;
    }
    const bool cacheableWater = localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
                                (planetary == nullptr || !planetary->hasAuthoritativeMoltenSurface);
    const bool cacheableMagma = localFlow.fluidKind == SurfaceFlowFluidKind::Magma &&
                                (planetary == nullptr || !planetary->hasAuthoritativeSurfaceWater);
    return cacheableWater || cacheableMagma;
}

void buildDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk,
                                           const SurfaceRelief& relief, const PlanetarySurfaceRelief* planetary,
                                           const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                           double radiusMeters) {
    baseOutput.patchToChartVelocityBasis = detail::computePatchToChartVelocityBasis(localFlow, explorer);
    baseOutput.continuousHeightfieldTemplates.assign(continuousHeightfieldPaddedElevationCount,
                                                     DynamicFlowCellTemplate{});
    const bool isMagmaFlow = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    const std::uint64_t planetaryCrustSeed =
        (isMagmaFlow && planetary != nullptr) ? derivePlanetaryBasaltCrustSeed(planetary->planetSeed) : 0U;
    baseOutput.continuousHeightfieldMagmaVertices.assign(isMagmaFlow ? continuousHeightfieldPaddedElevationCount : 0U,
                                                         CachedDynamicMagmaHeightfieldVertex{});
    baseOutput.hasAnyBlendedCell = false;
    auto& regionalImpactCraters = engine::surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
    PreparedHeightfieldRegionContext regionContext{};
    regionContext.spacingMeters = static_cast<double>(chunk.z) / static_cast<double>(cellsPerSide);
    regionContext.originMeters = glm::dvec2{chunk.x, chunk.y};
    baseOutput.geologicalStructureWord = neutralPackedGeologicalStructureWord();
    baseOutput.chunkLayerCoverWords = {};
    if (planetary != nullptr) {
        regionContext = prepareContinuousHeightfieldRegionContext(chunk, invalidDelaunayTriangleHint, *planetary,
                                                                  explorer, radiusMeters, regionalImpactCraters);
    }
    const bool layeredSurfaceEnabled = !isMagmaFlow && planetary != nullptr && planetary->processFields.valid;
    SurfaceChunkLayerRegimeAccumulator layerAccumulator{};
    const bool includeDiagonalGhostCorners = !isMagmaFlow && (chunk.z <= maximumTranslucentWaterChunkMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false, interiorColumn = false;
            if (!isActiveHeightfieldPaddedVertex(paddedRow, paddedColumn, interiorRow, interiorColumn) &&
                !includeDiagonalGhostCorners) {
                continue;
            }
            const bool ghostBorderOnly = !(interiorRow && interiorColumn);
            const int gridRow = static_cast<int>(paddedRow) - 1, gridColumn = static_cast<int>(paddedColumn) - 1;
            const glm::dvec2 chartPoint =
                regionContext.originMeters + glm::dvec2{static_cast<double>(gridColumn) * regionContext.spacingMeters,
                                                        static_cast<double>(gridRow) * regionContext.spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            double primaryElevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
            SurfaceMaterialSample primarySample{.column = relief.reference,
                                                .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb};
            if (planetary != nullptr) {
                primarySample = samplePlanetarySurfaceWithHint(
                    *planetary, direction, regionContext.hintTriangleIndex, &primaryElevationMeters, nullptr,
                    regionContext.activeRegionalCraters, ghostBorderOnly, regionContext.activeSingleTrianglePointer(),
                    regionContext.spacingMeters);
            }
            const ResolvedLayeredSurfaceVertexAlbedo resolvedVertexAlbedo = resolveLayeredSurfaceVertexAlbedo(
                primarySample.matteAlbedoRgb, primarySample.opticalProperties.snowIceCover, primarySample.layerStack,
                layeredSurfaceEnabled, primarySample.oceanSurfaceDecomposition.hasWater, 0.0f, false,
                primarySample.surfaceTemperatureKelvin);
            SurfaceOpticalProperties templateBaseOptical = primarySample.opticalProperties;
            templateBaseOptical.snowIceCover = resolvedVertexAlbedo.snowIceCover;
            if (layeredSurfaceEnabled && !ghostBorderOnly) {
                accumulateSurfaceChunkLayerVertex(layerAccumulator, gridRow, gridColumn, primarySample.layerStack,
                                                  resolvedVertexAlbedo.isDrySolidLand);
            }
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            DynamicFlowCellTemplate vertexTemplate = buildDynamicFlowCellTemplate(
                localFlow, direction, primaryElevationMeters, primarySample.surfaceTemperatureKelvin,
                resolvedVertexAlbedo.albedoRgb, baseOutput.hasAnyBlendedCell, templateBaseOptical);
            vertexTemplate.oceanSurfaceDecomposition = primarySample.oceanSurfaceDecomposition;
            baseOutput.continuousHeightfieldTemplates[paddedIndex] = vertexTemplate;
            if (isMagmaFlow) {
                baseOutput.continuousHeightfieldMagmaVertices[paddedIndex] = buildDynamicMagmaHeightfieldVertex(
                    primarySample, localFlow, direction, regionContext.spacingMeters, planetaryCrustSeed);
            }
        }
    }
    SurfaceChunkLayerSummary layerSummary{};
    baseOutput.chunkLayerCoverWords =
        finalizeSurfaceChunkLayerCoverWords(layerAccumulator, layeredSurfaceEnabled, &layerSummary);
    if (planetary != nullptr) {
        baseOutput.geologicalStructureWord = buildSurfaceChunkGeologicalStructureWord(
            chunk, *planetary, explorer, radiusMeters, regionContext.hintTriangleIndex,
            layeredSurfaceEnabled ? &layerSummary : nullptr);
    }
    refreshDynamicChunkBaseWaterBounds(baseOutput, localFlow.gridSideCells);
    if (baseOutput.hasAnyBlendedCell) {
        buildStaticWaterHeightfieldOpaquePassIfEligible(baseOutput, chunk, localFlow);
    }
}

void reprojectDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseInOut,
                                               const LocalSurfaceFlowSnapshot& localFlow,
                                               const SurfaceExplorer& explorer) noexcept {
    baseInOut.patchToChartVelocityBasis = detail::computePatchToChartVelocityBasis(localFlow, explorer);
    baseInOut.hasAnyBlendedCell = false;
    const bool includeDiagonalGhostCorners = (baseInOut.chunk.z <= maximumTranslucentWaterChunkMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false, interiorColumn = false;
            if (!isActiveHeightfieldPaddedVertex(paddedRow, paddedColumn, interiorRow, interiorColumn) &&
                !includeDiagonalGhostCorners) {
                continue;
            }
            projectDynamicFlowCellTemplateOntoLocalFlow(
                localFlow,
                baseInOut.continuousHeightfieldTemplates[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn],
                baseInOut.hasAnyBlendedCell);
        }
    }
    refreshDynamicChunkBaseWaterBounds(baseInOut, localFlow.gridSideCells);
}

void bakeDynamicContinuousHeightfieldFromBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                              const LocalSurfaceFlowSnapshot& localFlow, bool hasActiveWater,
                                              const PlanetarySurfaceRelief* planetary, double radiusMeters,
                                              bool omitCachedStaticOpaquePass) {
    resetContinuousHeightfieldChunkOutput(output);
    if (localFlow.fluidKind == SurfaceFlowFluidKind::Magma && !base.continuousHeightfieldMagmaVertices.empty()) {
        bakeDynamicMagmaHeightfieldFromStaticBase(output, base, localFlow, planetary, radiusMeters);
        return;
    }
    if (localFlow.fluidKind == SurfaceFlowFluidKind::Water && base.chunk.z <= maximumTranslucentWaterChunkMeters &&
        base.staticWaterHeightfieldOpaquePass && base.staticWaterHeightfieldOpaquePass->valid) {
        if (!hasActiveWater && omitCachedStaticOpaquePass) {
            output.roofKind = SurfaceChunkRoofKind::Uniform;
            output.omitOpaqueRoofPass = true;
            updateEstimatedSurfaceChunkBytes(output);
            return;
        }
        bakeDynamicWaterHeightfieldFromStaticBase(output, base, localFlow, omitCachedStaticOpaquePass);
        return;
    }
    const bool separateTranslucentWater =
        hasActiveWater && localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
        base.chunk.z <= maximumTranslucentWaterChunkMeters &&
        !scanHeightfieldTemplatesForFloatingSeaIce(base.continuousHeightfieldTemplates);
    std::array<float, continuousHeightfieldPaddedElevationCount + 3U> primaryElevations{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryTemperatures{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryAlbedos{};
    auto& waterGrid = acquireThreadLocalTranslucentWaterChunkGrid();
    bool initializedWaterGrid = false;
    PackedAlbedoCache albedoCache{};
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false, interiorColumn = false;
            if (!isActiveHeightfieldPaddedVertex(paddedRow, paddedColumn, interiorRow, interiorColumn) &&
                !separateTranslucentWater) {
                continue;
            }
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const DynamicFlowCellTemplate& vertexTemplate = base.continuousHeightfieldTemplates[paddedIndex];
            if (!(interiorRow && interiorColumn)) {
                if (!separateTranslucentWater) {
                    primaryElevations[paddedIndex] =
                        evaluateDynamicFlowCornerElevationMeters(localFlow, vertexTemplate);
                    continue;
                }
                TranslucentWaterSample ghostWaterSample{};
                const float rawElevationMeters = evaluateDynamicFlowCornerElevationMeters(
                    localFlow, vertexTemplate, &ghostWaterSample, false, base.patchToChartVelocityBasis);
                recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                      ghostWaterSample);
                primaryElevations[paddedIndex] = static_cast<float>(resolveOpaquePassElevationForTranslucentWater(
                    static_cast<double>(rawElevationMeters), ghostWaterSample));
                continue;
            }
            evaluateDynamicHeightfieldInteriorVertex(localFlow, vertexTemplate, separateTranslucentWater, paddedRow,
                                                     paddedColumn, paddedIndex, albedoCache, waterGrid,
                                                     initializedWaterGrid, primaryElevations, primaryTemperatures,
                                                     primaryAlbedos, base.patchToChartVelocityBasis);
        }
    }
    writeSurfaceChunkLayerCoverPadding(base.chunkLayerCoverWords, primaryTemperatures, primaryAlbedos);
    commitContinuousHeightfieldRoofWords(output, base.chunk, primaryElevations, primaryTemperatures, primaryAlbedos,
                                         base.geologicalStructureWord);
    if (initializedWaterGrid) {
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, base.chunk, waterGrid,
                                   &output.waterSurfaceHasDryShorelineVertex);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
