#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeDynamicWaterFromStaticBase.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildDynamicWaterStaticBase.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowPassHelpers.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicMagmaHeightfield.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] bool isActiveHeightfieldPaddedVertex(std::size_t paddedRow, std::size_t paddedColumn,
                                                   bool& interiorRowOut, bool& interiorColumnOut) noexcept {
    const int gridRow = static_cast<int>(paddedRow) - 1;
    const int gridColumn = static_cast<int>(paddedColumn) - 1;
    interiorRowOut = gridRow >= 0 && gridRow <= cellsPerSide;
    interiorColumnOut = gridColumn >= 0 && gridColumn <= cellsPerSide;
    return interiorRowOut || interiorColumnOut;
}

} // namespace

bool continuousHeightfieldChunkOverlapsFlow(glm::vec4 chunk, const LocalSurfaceFlowSnapshot& localFlow,
                                            const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 minimumChart{static_cast<double>(chunk.x) - spacingMeters,
                                  static_cast<double>(chunk.y) - spacingMeters};
    const glm::dvec2 maximumChart{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + spacingMeters,
                                  static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + spacingMeters};
    return chartBoundsOverlapLocalSurfaceFlow(localFlow, explorer, radiusMeters, minimumChart, maximumChart);
}

bool canCacheDynamicContinuousHeightfield(const SurfaceRelief& relief, const PlanetarySurfaceRelief* planetary,
                                          const LocalSurfaceFlowSnapshot& localFlow, glm::vec4 chunk,
                                          const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    if (planetary == nullptr || chunk.z < continuousHeightfieldMinimumChunkMeters ||
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) ||
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        return false;
    }
    const bool cacheableWater =
        localFlow.fluidKind == SurfaceFlowFluidKind::Water && !planetary->hasAuthoritativeMoltenSurface;
    const bool cacheableMagma =
        localFlow.fluidKind == SurfaceFlowFluidKind::Magma && !planetary->hasAuthoritativeSurfaceWater;
    if (!cacheableWater && !cacheableMagma) {
        return false;
    }
    if (planetary->hasSurfaceGaps && chunk.z < 256.0f) {
        std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        if (chunkMayHavePlanetarySurfaceGaps(chunk, *planetary, explorer, radiusMeters, hintTriangleIndex)) {
            return false;
        }
    }
    return true;
}

void buildDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk,
                                           const PlanetarySurfaceRelief& planetary,
                                           const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                           double radiusMeters) {
    baseOutput.continuousHeightfieldTemplates.assign(continuousHeightfieldPaddedElevationCount,
                                                     DynamicFlowCellTemplate{});
    const bool isMagmaFlow = localFlow.fluidKind == SurfaceFlowFluidKind::Magma;
    const std::uint64_t planetaryCrustSeed = isMagmaFlow ? derivePlanetaryBasaltCrustSeed(planetary.planetSeed) : 0U;
    if (isMagmaFlow) {
        baseOutput.continuousHeightfieldMagmaVertices.assign(continuousHeightfieldPaddedElevationCount,
                                                             CachedDynamicMagmaHeightfieldVertex{});
    } else {
        baseOutput.continuousHeightfieldMagmaVertices.clear();
    }
    baseOutput.hasAnyBlendedCell = false;

    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    PreparedHeightfieldRegionContext regionContext = prepareContinuousHeightfieldRegionContext(
        chunk, invalidDelaunayTriangleHint, planetary, explorer, radiusMeters, regionalImpactCraters);

    const bool includeDiagonalGhostCorners = !isMagmaFlow && (chunk.z <= maximumTranslucentWaterChunkMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false;
            bool interiorColumn = false;
            if (!isActiveHeightfieldPaddedVertex(paddedRow, paddedColumn, interiorRow, interiorColumn) &&
                !includeDiagonalGhostCorners) {
                continue;
            }
            const bool ghostBorderOnly = !(interiorRow && interiorColumn);
            const int gridRow = static_cast<int>(paddedRow) - 1;
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const glm::dvec2 chartPoint =
                regionContext.originMeters + glm::dvec2{static_cast<double>(gridColumn) * regionContext.spacingMeters,
                                                        static_cast<double>(gridRow) * regionContext.spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            const auto sample = samplePlanetarySurfaceDualStageWithHint(
                planetary, direction, regionContext.hintTriangleIndex, PlanetaryCascadeEvaluationMode::BaseOnly, false,
                nullptr, regionContext.activeRegionalCraters, ghostBorderOnly, regionContext.activeSingleTriangle,
                regionContext.spacingMeters);
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            DynamicFlowCellTemplate vertexTemplate = buildDynamicFlowCellTemplate(
                localFlow, direction, sample.primaryElevationMeters, sample.primary.surfaceTemperatureKelvin,
                sample.primary.matteAlbedoRgb, baseOutput.hasAnyBlendedCell);
            vertexTemplate.oceanSurfaceDecomposition = sample.primary.oceanSurfaceDecomposition;
            baseOutput.continuousHeightfieldTemplates[paddedIndex] = vertexTemplate;
            if (isMagmaFlow) {
                baseOutput.continuousHeightfieldMagmaVertices[paddedIndex] = buildDynamicMagmaHeightfieldVertex(
                    sample.primary, localFlow, direction, regionContext.spacingMeters, planetaryCrustSeed);
            }
        }
    }
    refreshDynamicChunkBaseWaterBounds(baseOutput, localFlow.gridSideCells);
    if (baseOutput.hasAnyBlendedCell) {
        buildStaticWaterHeightfieldOpaquePassIfEligible(baseOutput, chunk, planetary, localFlow, explorer, radiusMeters,
                                                        regionContext.hintTriangleIndex);
    }
}

void reprojectDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseInOut,
                                               const LocalSurfaceFlowSnapshot& localFlow) noexcept {
    baseInOut.hasAnyBlendedCell = false;
    const bool includeDiagonalGhostCorners = (baseInOut.chunk.z <= maximumTranslucentWaterChunkMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false;
            bool interiorColumn = false;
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
                                              const PlanetarySurfaceRelief* planetary, const SurfaceExplorer* explorer,
                                              double radiusMeters) {
    output.mixedRoofWords.clear();
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.wallWords.clear();
    output.waterSurfaceWords.clear();
    output.waterVoxelRoofWords.clear();
    output.waterWallWords.clear();
    output.roofKind = SurfaceChunkRoofKind::Heightfield;
    output.bakedMagmaCrustEpoch = 0U;
    output.bakedWithNonBlockingFallback = false;
    output.bakedWithMagmaCrust = false;

    if (localFlow.fluidKind == SurfaceFlowFluidKind::Magma && !base.continuousHeightfieldMagmaVertices.empty()) {
        bakeDynamicMagmaHeightfieldFromStaticBase(output, base, localFlow, planetary, radiusMeters);
        return;
    }
    if (hasActiveWater && localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
        base.chunk.z <= maximumTranslucentWaterChunkMeters && base.staticWaterHeightfieldOpaquePass &&
        base.staticWaterHeightfieldOpaquePass->valid) {
        bakeDynamicWaterHeightfieldFromStaticBase(output, base, localFlow);
        return;
    }

    std::array<bool, 4U> sideBordersCombinedSeaIce{};
    const bool separateTranslucentWater =
        hasActiveWater && localFlow.fluidKind == SurfaceFlowFluidKind::Water &&
        base.chunk.z <= maximumTranslucentWaterChunkMeters &&
        !scanHeightfieldTemplatesForFloatingSeaIce(base.continuousHeightfieldTemplates, sideBordersCombinedSeaIce);
    std::array<float, continuousHeightfieldPaddedElevationCount + 3U> primaryElevations{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryTemperatures{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryAlbedos{};
    thread_local TranslucentWaterChunkGrid waterGrid{};
    bool initializedWaterGrid = false;
    PackedAlbedoCache albedoCache{};

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            bool interiorRow = false;
            bool interiorColumn = false;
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
                const float rawElevationMeters =
                    evaluateDynamicFlowCornerElevationMeters(localFlow, vertexTemplate, &ghostWaterSample, false);
                recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                      ghostWaterSample);
                primaryElevations[paddedIndex] = ghostWaterSample.hasWater
                                                     ? static_cast<float>(resolveOpaquePassElevationForTranslucentWater(
                                                           static_cast<double>(rawElevationMeters), ghostWaterSample))
                                                     : rawElevationMeters;
                continue;
            }
            evaluateDynamicHeightfieldInteriorVertex(
                localFlow, vertexTemplate, separateTranslucentWater, paddedRow, paddedColumn, paddedIndex, albedoCache,
                waterGrid, initializedWaterGrid, primaryElevations, primaryTemperatures, primaryAlbedos);
        }
    }

    commitContinuousHeightfieldRoofWords(output, base.chunk, primaryElevations, primaryTemperatures, primaryAlbedos);
    if (initializedWaterGrid) {
        std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
        detectNeighborChunkSeaIceBorders(base.chunk, planetary, explorer, radiusMeters, hintTriangleIndex,
                                         sideBordersCombinedSeaIce);
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, base.chunk, waterGrid);
        appendWaterHeightfieldClosureSkirts(output.wallWords, base.chunk, primaryElevations, primaryTemperatures,
                                            primaryAlbedos, waterGrid, sideBordersCombinedSeaIce);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
