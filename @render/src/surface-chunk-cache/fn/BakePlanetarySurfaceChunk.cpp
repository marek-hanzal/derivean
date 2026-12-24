#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

void bakePlanetarySurfaceChunk(CachedSurfaceChunkGeometry& output, const SurfaceChunkSampling& sampling,
                               const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                               const SurfaceExplorer& explorer, double radiusMeters, bool ignoreLocalFlow) {
    const auto& [chunk, hintSeed, uniformCell, uniformOceanDecomposition] = sampling;
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const bool touchesLocalFlow =
        !ignoreLocalFlow && relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                           origin - glm::dvec2{borderPaddingMeters},
                                           origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const bool touchesLiveBolideCraters =
        relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
        engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *relief.liveBolideCraters, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
            origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const bool touchesLiveSeismicEdits =
        relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
        engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *relief.liveSeismicEdits, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
            origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const ChunkMagmaCrustContext magmaCrustContext = makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    SurfaceRelief filteredRelief{};
    const SurfaceRelief* activeRelief = &relief;
    if (ignoreLocalFlow && relief.localFlow != nullptr && (touchesLiveBolideCraters || touchesLiveSeismicEdits)) {
        filteredRelief = relief;
        filteredRelief.localFlow.reset();
        activeRelief = &filteredRelief;
    }
    const bool usesReliefOverlay = touchesLocalFlow || touchesLiveBolideCraters || touchesLiveSeismicEdits;

    // Only the finest chunk level renders discrete voxels; every coarser level renders a continuous stitched
    // heightfield. Skip translucent water separation entirely on dry/airless/magma worlds for zero CPU overhead.
    const bool worldHasLiquidWater =
        planetary.hasAuthoritativeSurfaceWater ||
        (activeRelief->localFlow && activeRelief->localFlow->fluidKind == SurfaceFlowFluidKind::Water);
    const bool separateTranslucentWater = worldHasLiquidWater && (chunk.z <= maximumTranslucentWaterChunkMeters);
    if (chunk.z >= continuousHeightfieldMinimumChunkMeters ||
        canUseHighSpeedFineHeightfield(explorer, &relief, &planetary)) {
        bakeContinuousHeightfieldChunk(output, chunk, hintSeed, *activeRelief, planetary, explorer, radiusMeters,
                                       usesReliefOverlay, &magmaCrustContext, separateTranslucentWater);
        output.bakedAsHighSpeedHeightfield = chunk.z < continuousHeightfieldMinimumChunkMeters;
        return;
    }

    output.bakedAsHighSpeedHeightfield = false;
    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const bool bordersContinuousHeightfield = chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    std::uint32_t hintTriangleIndex = hintSeed;
    if (uniformCell) {
        SampledSurfaceCell activeUniformCell = *uniformCell;
        if (separateTranslucentWater && uniformOceanDecomposition.hasWater) {
            const double uniformElevationMeters = surfaceVoxelColumnElevationMeters(uniformCell->column);
            const TranslucentWaterSample waterSample = makeTranslucentWaterSampleFromDecomposition(
                uniformOceanDecomposition, uniformElevationMeters, uniformCell->surfaceTemperatureKelvin,
                uniformCell->matteAlbedoRgb);
            activeUniformCell =
                resolveOpaquePassSolidCellForTranslucentWater(*uniformCell, uniformElevationMeters, waterSample, true);
            bakeUniformSurfaceChunk(output, chunk, activeUniformCell);
            bakeUniformVoxelWaterChunkWords(output.waterVoxelRoofWords, output.waterWallWords, chunk, activeUniformCell,
                                            waterSample);
        } else {
            bakeUniformSurfaceChunk(output, chunk, activeUniformCell);
        }
        if (bordersContinuousHeightfield) {
            for (const auto& descriptor : surfaceBorderSideDescriptors) {
                if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                    appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, nullptr, &activeUniformCell,
                                               *activeRelief, planetary, explorer, radiusMeters, usesReliefOverlay,
                                               hintTriangleIndex, nullptr, &magmaCrustContext);
                }
            }
        }
        output.bakedWithNonBlockingFallback = false;
        output.bakedWithMagmaCrust = false;
        output.bakedMagmaCrustEpoch = 0U;
        updateEstimatedSurfaceChunkBytes(output);
        return;
    }

    bool appliedAnyMagmaCrust = false;
    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    SingleDelaunayTriangleRegion singleTriangleRegion{};
    prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
                                    origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters},
                                    regionalImpactCraters, &hintTriangleIndex, &singleTriangleRegion);
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        singleTriangleRegion.valid ? &singleTriangleRegion : nullptr;
    const auto readSurfaceCell = [&](glm::dvec2 centerCell, TranslucentWaterSample* waterSampleOut = nullptr) {
        const glm::dvec2 chartPoint = origin + centerCell * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        double primaryElevationMeters = 0.0;
        const SurfaceMaterialSample sample = sampleStaticPlanetaryWithMagmaCrust(
            *activeRelief, planetary, direction, hintTriangleIndex, usesReliefOverlay, magmaCrustContext, spacingMeters,
            true, appliedAnyMagmaCrust, primaryElevationMeters, activeRegionalCraters, false, activeSingleTriangle);
        if (separateTranslucentWater &&
            (sample.oceanSurfaceDecomposition.hasWater || sample.oceanSurfaceDecomposition.hasNearbyWaterSurface)) {
            return resolveOpaquePassCellFromMaterialSample(sample, primaryElevationMeters, !touchesLocalFlow, true,
                                                           waterSampleOut);
        }
        return SampledSurfaceCell{
            .column = sample.column,
            .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
            .matteAlbedoRgb = sample.matteAlbedoRgb,
            .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(
                sample.matteAlbedoRgb,
                separateTranslucentWater ? 0.0f : computeSurfaceMaterialLiquidWaterFraction(sample),
                !separateTranslucentWater && computeSurfaceMaterialContinuousWaterMeshFlag(sample),
                sample.opticalProperties.snowIceCover),
            .stratigraphy =
                touchesLocalFlow ? StratigraphicWallProfile{} : makeStratigraphicWallProfile(sample.stratigraphy),
            .opticalProperties = sample.opticalProperties,
        };
    };

    SampledChunkCells cells{};
    thread_local TranslucentWaterChunkGrid waterGrid{};
    thread_local VoxelWaterChunkSamples voxelWaterSamples{};
    voxelWaterSamples.anyWaterSample = false;
    bool initializedWaterGrid = false;
    const auto ensureWaterGridInitialized = [&]() noexcept {
        if (!initializedWaterGrid) {
            waterGrid = {};
            initializedWaterGrid = true;
        }
    };
    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        const std::size_t column = cellIndex % sideCells;
        const std::size_t row = cellIndex / sideCells;
        TranslucentWaterSample cellWaterSample{};
        cells[cellIndex] = readSurfaceCell(glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5,
                                           separateTranslucentWater ? &cellWaterSample : nullptr);
        if (separateTranslucentWater) {
            recordVoxelWaterInteriorCellSample(voxelWaterSamples, waterGrid, initializedWaterGrid, cellIndex, row,
                                               column, cellWaterSample);
        }
    }

    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = static_cast<float>(spacingMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            if (!separateTranslucentWater && !interiorRow && !interiorColumn) {
                continue;
            }
            const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(gridColumn) * spacingMeters,
                                                              static_cast<double>(gridRow) * spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            double primaryElevationMeters = 0.0;
            const SurfaceMaterialSample cornerSample = sampleStaticPlanetaryWithMagmaCrust(
                *activeRelief, planetary, direction, hintTriangleIndex, usesReliefOverlay, magmaCrustContext,
                spacingMeters, false, appliedAnyMagmaCrust, primaryElevationMeters, activeRegionalCraters, true,
                activeSingleTriangle);
            double cornerElevationMeters = primaryElevationMeters;
            const auto& ocean = cornerSample.oceanSurfaceDecomposition;
            if (separateTranslucentWater && (ocean.hasWater || ocean.hasNearbyWaterSurface)) {
                const TranslucentWaterSample cornerWaterSample = makeTranslucentWaterSampleFromDecomposition(
                    ocean, primaryElevationMeters, cornerSample.surfaceTemperatureKelvin, cornerSample.matteAlbedoRgb,
                    cornerSample.breakingWaveFoamFraction);
                ensureWaterGridInitialized();
                recordTranslucentWaterGridSample(waterGrid, paddedRow, paddedColumn, cornerWaterSample);
                cornerElevationMeters =
                    resolveMixedChunkOpaqueCornerElevationMeters(primaryElevationMeters, cornerWaterSample);
            }
            continuousGrid.cornerElevationsMeters[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn] =
                static_cast<float>(cornerElevationMeters);
        }
    }

    const auto borderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield,
        [&](const SurfaceBorderSideDescriptor& descriptor, int offset, int width) {
            const glm::ivec2 corner = descriptor.startVertex + offset * descriptor.tangentDirection;
            const glm::dvec2 center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(descriptor.tangentDirection +
                                                                                      descriptor.outwardDirection);
            TranslucentWaterSample borderWaterSample{};
            const SampledSurfaceCell neighborCell =
                readSurfaceCell(center, separateTranslucentWater ? &borderWaterSample : nullptr);
            if (separateTranslucentWater) {
                recordVoxelWaterBorderCellSample(voxelWaterSamples, descriptor.sideBit, offset, width,
                                                 borderWaterSample);
            }
            return neighborCell;
        });

    finalizeFinestChunkWithVoxelWater(output, chunk, cells, borderLines, continuousGrid, waterGrid,
                                      initializedWaterGrid, separateTranslucentWater, voxelWaterSamples, radiusMeters);
    if (bordersContinuousHeightfield) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, &cells, nullptr, *activeRelief,
                                           planetary, explorer, radiusMeters, usesReliefOverlay, hintTriangleIndex,
                                           &continuousGrid, &magmaCrustContext, activeRegionalCraters);
            }
        }
    }
    output.bakedWithNonBlockingFallback = false;
    output.bakedWithMagmaCrust = appliedAnyMagmaCrust;
    output.bakedMagmaCrustEpoch =
        appliedAnyMagmaCrust ? computeStaticChunkMagmaCrustEpoch(chunk.z, magmaCrustContext.elapsedSeconds) : 0U;
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
