#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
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
                                          const LocalSurfaceFlowSnapshot& localFlow, glm::vec4 chunk) noexcept {
    return planetary != nullptr && chunk.z >= continuousHeightfieldMinimumChunkMeters &&
           localFlow.fluidKind == SurfaceFlowFluidKind::Water && !planetary->hasSurfaceGaps &&
           !planetary->hasAuthoritativeMoltenSurface &&
           !engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
           !engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
}

void buildDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk,
                                           const PlanetarySurfaceRelief& planetary,
                                           const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                           double radiusMeters) {
    baseOutput.continuousHeightfieldTemplates.assign(continuousHeightfieldPaddedElevationCount,
                                                     DynamicFlowCellTemplate{});
    baseOutput.hasAnyBlendedCell = false;

    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    PreparedHeightfieldRegionContext regionContext = prepareContinuousHeightfieldRegionContext(
        chunk, invalidDelaunayTriangleHint, planetary, explorer, radiusMeters, regionalImpactCraters);

    const bool includeDiagonalGhostCorners = (chunk.z <= maximumTranslucentWaterChunkMeters);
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
            DynamicFlowCellTemplate vertexTemplate = buildDynamicFlowCellTemplate(
                localFlow, direction, sample.primaryElevationMeters, sample.primary.surfaceTemperatureKelvin,
                sample.primary.matteAlbedoRgb, baseOutput.hasAnyBlendedCell);
            vertexTemplate.oceanSurfaceDecomposition = sample.primary.oceanSurfaceDecomposition;
            baseOutput.continuousHeightfieldTemplates[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn] =
                vertexTemplate;
        }
    }
    refreshDynamicChunkBaseWaterBounds(baseOutput, localFlow.gridSideCells);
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
    const auto recordWaterIfPresent = [&](std::size_t paddedRow, std::size_t paddedColumn,
                                          const TranslucentWaterSample& sample) noexcept {
        if (sample.hasWater || sample.hasNearbyWaterSurface) {
            if (!initializedWaterGrid) {
                waterGrid = {};
                initializedWaterGrid = true;
            }
            recordTranslucentWaterGridSample(waterGrid, paddedRow, paddedColumn, sample);
        }
    };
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
                if (separateTranslucentWater) {
                    TranslucentWaterSample ghostWaterSample{};
                    const float rawElevationMeters =
                        evaluateDynamicFlowCornerElevationMeters(localFlow, vertexTemplate, &ghostWaterSample, false);
                    recordWaterIfPresent(paddedRow, paddedColumn, ghostWaterSample);
                    primaryElevations[paddedIndex] =
                        ghostWaterSample.hasWater ? static_cast<float>(resolveOpaquePassElevationForTranslucentWater(
                                                        static_cast<double>(rawElevationMeters), ghostWaterSample))
                                                  : rawElevationMeters;
                } else {
                    primaryElevations[paddedIndex] =
                        evaluateDynamicFlowCornerElevationMeters(localFlow, vertexTemplate);
                }
                continue;
            }
            const std::size_t vertexIndex =
                static_cast<std::size_t>(static_cast<int>(paddedRow) - 1) * heightfieldVerticesPerSide +
                static_cast<std::size_t>(static_cast<int>(paddedColumn) - 1);
            const float baseLiquidWaterFraction =
                separateTranslucentWater
                    ? 0.0f
                    : computeOceanDecompositionLiquidWaterFraction(vertexTemplate.oceanSurfaceDecomposition);
            const bool baseContinuousWaterMesh =
                !separateTranslucentWater &&
                computeOceanDecompositionContinuousWaterMeshFlag(vertexTemplate.oceanSurfaceDecomposition);
            if (!separateTranslucentWater && vertexTemplate.southWestIndex == invalidLocalFlowCellIndex) {
                primaryElevations[paddedIndex] = static_cast<float>(vertexTemplate.baseElevationMeters);
                primaryTemperatures[vertexIndex] = vertexTemplate.baseTemperatureKelvin;
                primaryAlbedos[vertexIndex] = albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb,
                                                               baseLiquidWaterFraction, baseContinuousWaterMesh);
                continue;
            }
            double continuousElevationMeters = vertexTemplate.baseElevationMeters;
            const SampledSurfaceCell baseCell{
                .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
                .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
                .packedMatteAlbedo = albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb, baseLiquidWaterFraction,
                                                      baseContinuousWaterMesh),
            };
            TranslucentWaterSample vertexWaterSample{};
            const SampledSurfaceCell evaluated =
                evaluateDynamicFlowCell(localFlow, vertexTemplate, baseCell, albedoCache, &continuousElevationMeters,
                                        separateTranslucentWater ? &vertexWaterSample : nullptr);
            if (separateTranslucentWater) {
                recordWaterIfPresent(paddedRow, paddedColumn, vertexWaterSample);
            }
            if (separateTranslucentWater && vertexWaterSample.hasWater) {
                double opaqueElevationMeters = continuousElevationMeters;
                const SampledSurfaceCell opaqueCell = resolveOpaquePassSolidCellForTranslucentWater(
                    evaluated, continuousElevationMeters, vertexWaterSample, false, &opaqueElevationMeters);
                primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
                primaryTemperatures[vertexIndex] = opaqueCell.surfaceTemperatureKelvin;
                primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
            } else {
                primaryElevations[paddedIndex] = static_cast<float>(continuousElevationMeters);
                primaryTemperatures[vertexIndex] = evaluated.surfaceTemperatureKelvin;
                primaryAlbedos[vertexIndex] = evaluated.packedMatteAlbedo != 0.0f
                                                  ? evaluated.packedMatteAlbedo
                                                  : albedoCache.pack(evaluated.matteAlbedoRgb);
            }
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
