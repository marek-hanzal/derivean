#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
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
    const auto& [chunk, hintSeed, uniformCell] = sampling;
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
    // heightfield.
    if (chunk.z >= continuousHeightfieldMinimumChunkMeters) {
        bakeContinuousHeightfieldChunk(output, chunk, hintSeed, *activeRelief, planetary, explorer, radiusMeters,
                                       usesReliefOverlay, &magmaCrustContext);
        return;
    }

    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const bool bordersContinuousHeightfield = chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    PlanetaryCascadeTileFootprint tileFootprint{};
    std::uint32_t hintTriangleIndex = hintSeed;
    if (uniformCell) {
        bakeUniformSurfaceChunk(output, chunk, *uniformCell);
        if (bordersContinuousHeightfield) {
            for (const auto& descriptor : surfaceBorderSideDescriptors) {
                if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                    appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, nullptr, &*uniformCell,
                                               *activeRelief, planetary, explorer, radiusMeters, usesReliefOverlay,
                                               hintTriangleIndex, nullptr, &tileFootprint, &magmaCrustContext);
                }
            }
        }
        bool anyMissingTile = false;
        tileFootprint.finalize(output.touchedCascadeTileKeys, output.bakedCascadePresenceHash, anyMissingTile);
        output.bakedWithNonBlockingFallback = highSpeedFlight && anyMissingTile;
        output.observedInconsistentCascadeDuringBake = tileFootprint.observedInconsistentPresence;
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
    const auto readSurfaceCell = [&](glm::dvec2 centerCell) {
        const glm::dvec2 chartPoint = origin + centerCell * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const auto dualSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            *activeRelief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::StageCOnly,
            highSpeedFlight, &tileFootprint, usesReliefOverlay, magmaCrustContext, spacingMeters, true,
            appliedAnyMagmaCrust, activeRegionalCraters, false, activeSingleTriangle);
        const auto& sample = dualSample.primary;
        return SampledSurfaceCell{
            .column = sample.column,
            .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
            .matteAlbedoRgb = sample.matteAlbedoRgb,
            .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(sample.matteAlbedoRgb),
            .stratigraphy =
                touchesLocalFlow ? StratigraphicWallProfile{} : makeStratigraphicWallProfile(sample.stratigraphy),
        };
    };

    SampledChunkCells cells{};
    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        const std::size_t column = cellIndex % sideCells;
        const std::size_t row = cellIndex / sideCells;
        cells[cellIndex] = readSurfaceCell(glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5);
    }

    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = static_cast<float>(spacingMeters);
    for (std::size_t row = 0U; row < heightfieldVerticesPerSide; ++row) {
        for (std::size_t column = 0U; column < heightfieldVerticesPerSide; ++column) {
            const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(column) * spacingMeters,
                                                              static_cast<double>(row) * spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            const auto dualSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
                *activeRelief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::StageCOnly,
                highSpeedFlight, &tileFootprint, usesReliefOverlay, magmaCrustContext, spacingMeters, false,
                appliedAnyMagmaCrust, activeRegionalCraters, true, activeSingleTriangle);
            continuousGrid.cornerElevationsMeters[row * heightfieldVerticesPerSide + column] =
                static_cast<float>(dualSample.primaryElevationMeters);
        }
    }

    const auto borderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield,
        [&](const SurfaceBorderSideDescriptor& descriptor, int offset, int width) {
            const glm::ivec2 corner = descriptor.startVertex + offset * descriptor.tangentDirection;
            const glm::dvec2 center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(descriptor.tangentDirection +
                                                                                      descriptor.outwardDirection);
            return readSurfaceCell(center);
        });

    bakeSampledSurfaceChunk(output, chunk, cells, borderLines, radiusMeters, {}, &continuousGrid);
    if (bordersContinuousHeightfield) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, &cells, nullptr, *activeRelief,
                                           planetary, explorer, radiusMeters, usesReliefOverlay, hintTriangleIndex,
                                           &continuousGrid, &tileFootprint, &magmaCrustContext, activeRegionalCraters);
            }
        }
    }
    bool anyMissingTile = false;
    tileFootprint.finalize(output.touchedCascadeTileKeys, output.bakedCascadePresenceHash, anyMissingTile);
    output.bakedWithNonBlockingFallback = highSpeedFlight && anyMissingTile;
    output.observedInconsistentCascadeDuringBake = tileFootprint.observedInconsistentPresence;
    output.bakedWithMagmaCrust = appliedAnyMagmaCrust;
    output.bakedMagmaCrustEpoch =
        appliedAnyMagmaCrust ? computeStaticChunkMagmaCrustEpoch(chunk.z, magmaCrustContext.elapsedSeconds) : 0U;
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
