#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <array>
#include <cstddef>
#include <utility>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

template <std::size_t elementCount>
void packScalarGridWords(std::vector<glm::vec4>& destination, const std::array<float, elementCount>& values,
                         std::size_t wordCount) {
    for (std::size_t wordIndex = 0U; wordIndex < wordCount; ++wordIndex) {
        const std::size_t base = wordIndex * 4U;
        destination.emplace_back(values[base], values[base + 1U], values[base + 2U], values[base + 3U]);
    }
}

} // namespace

void commitContinuousHeightfieldRoofWords(
    CachedSurfaceChunkGeometry& output, glm::vec4 chunk,
    const std::array<float, continuousHeightfieldPaddedElevationCount + 3U>& primaryElevations,
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryTemperatures,
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos) {
    output.heightfieldRoofWords.reserve(heightfieldSurfaceChunkDrawWords);
    output.heightfieldRoofWords.push_back(chunk);
    output.heightfieldRoofWords.emplace_back(0.0f, 0.0f, 0.0f, 0.0f);
    packScalarGridWords(output.heightfieldRoofWords, primaryElevations, heightfieldPaddedElevationWords);
    packScalarGridWords(output.heightfieldRoofWords, primaryTemperatures, heightfieldVertexAttributeWords);
    packScalarGridWords(output.heightfieldRoofWords, primaryAlbedos, heightfieldVertexAttributeWords);
}

void bakeContinuousHeightfieldChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, std::uint32_t hintSeed,
                                    const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                                    const SurfaceExplorer& explorer, double radiusMeters, bool usesLocalFlow,
                                    const ChunkMagmaCrustContext* magmaCrustOverride, bool separateTranslucentWater) {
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

    constexpr std::size_t paddedElevationCount = heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide;
    constexpr std::size_t vertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    std::array<float, paddedElevationCount + 3U> primaryElevations{};
    std::array<float, vertexCount + 3U> primaryTemperatures{};
    std::array<float, vertexCount + 3U> primaryAlbedos{};
    thread_local TranslucentWaterChunkGrid waterGrid{};
    bool initializedWaterGrid = false;
    bool interiorFloatingSeaIceDetected = false;
    std::array<bool, 4U> sideBordersCombinedSeaIce{};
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

    const bool highSpeedFlight = isHighSpeedSurfaceFlight(explorer);
    const ChunkMagmaCrustContext crustContext = magmaCrustOverride != nullptr
                                                    ? *magmaCrustOverride
                                                    : makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    bool appliedAnyMagmaCrust = false;
    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    PreparedHeightfieldRegionContext regionContext = prepareContinuousHeightfieldRegionContext(
        chunk, hintSeed, planetary, explorer, radiusMeters, regionalImpactCraters);
    const double spacingMeters = regionContext.spacingMeters;
    const glm::dvec2 origin = regionContext.originMeters;
    std::uint32_t& hintTriangleIndex = regionContext.hintTriangleIndex;
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        regionContext.activeRegionalCraters;
    const SingleDelaunayTriangleRegion* activeSingleTriangle = regionContext.activeSingleTriangle;

    const auto sampleAndStoreVertex = [&](std::size_t paddedRow, std::size_t paddedColumn, bool interiorRow,
                                          bool interiorColumn) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const int gridColumn = static_cast<int>(paddedColumn) - 1;
        const bool ghostBorderOnly = !(interiorRow && interiorColumn);
        const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(gridColumn) * spacingMeters,
                                                          static_cast<double>(gridRow) * spacingMeters};
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const auto sample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::BaseOnly, highSpeedFlight,
            usesLocalFlow, crustContext, spacingMeters, false, appliedAnyMagmaCrust, activeRegionalCraters,
            ghostBorderOnly, activeSingleTriangle);
        const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
        const auto& ocean = sample.primary.oceanSurfaceDecomposition;
        if (separateTranslucentWater && isFloatingSeaIceHeightfieldSample(ocean)) {
            if (ghostBorderOnly) {
                recordGhostBorderSeaIceNeighbor(paddedRow, paddedColumn, sideBordersCombinedSeaIce);
            } else {
                interiorFloatingSeaIceDetected = true;
                return;
            }
        }
        if (separateTranslucentWater && (ocean.hasWater || ocean.hasNearbyWaterSurface)) {
            TranslucentWaterSample waterSample{};
            if (ghostBorderOnly) {
                waterSample = makeTranslucentWaterSampleFromDecomposition(
                    ocean, sample.primaryElevationMeters, sample.primary.surfaceTemperatureKelvin,
                    sample.primary.matteAlbedoRgb, sample.primary.breakingWaveFoamFraction);
                recordWaterIfPresent(paddedRow, paddedColumn, waterSample);
                primaryElevations[paddedIndex] = static_cast<float>(
                    resolveOpaquePassElevationForTranslucentWater(sample.primaryElevationMeters, waterSample));
                return;
            }
            double opaqueElevationMeters = sample.primaryElevationMeters;
            const SampledSurfaceCell opaqueCell = resolveOpaquePassCellFromMaterialSample(
                sample.primary, sample.primaryElevationMeters, false, false, &waterSample, &opaqueElevationMeters);
            recordWaterIfPresent(paddedRow, paddedColumn, waterSample);
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
            primaryTemperatures[vertexIndex] = opaqueCell.surfaceTemperatureKelvin;
            primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
            return;
        }
        primaryElevations[paddedIndex] = static_cast<float>(sample.primaryElevationMeters);
        if (interiorRow && interiorColumn) {
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            primaryTemperatures[vertexIndex] = sample.primary.surfaceTemperatureKelvin;
            primaryAlbedos[vertexIndex] = packSurfaceMatteAlbedoToSafeFloat(
                sample.primary.matteAlbedoRgb,
                separateTranslucentWater ? 0.0f : computeSurfaceMaterialLiquidWaterFraction(sample.primary),
                !separateTranslucentWater && computeSurfaceMaterialContinuousWaterMeshFlag(sample.primary));
        }
    };

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide && !interiorFloatingSeaIceDetected;
         ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U;
             paddedColumn < heightfieldPaddedVerticesPerSide && !interiorFloatingSeaIceDetected; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            if (!interiorRow && !interiorColumn) {
                continue;
            }
            sampleAndStoreVertex(paddedRow, paddedColumn, interiorRow, interiorColumn);
        }
    }
    if (interiorFloatingSeaIceDetected) {
        bakeContinuousHeightfieldChunk(output, chunk, hintSeed, relief, planetary, explorer, radiusMeters,
                                       usesLocalFlow, magmaCrustOverride, false);
        return;
    }
    if (initializedWaterGrid && waterGrid.anyInteriorWater) {
        constexpr std::size_t lastPaddedIndex = heightfieldPaddedVerticesPerSide - 1U;
        constexpr std::array<std::pair<std::size_t, std::size_t>, 4U> diagonalGhostCorners{{
            {0U, 0U},
            {0U, lastPaddedIndex},
            {lastPaddedIndex, 0U},
            {lastPaddedIndex, lastPaddedIndex},
        }};
        for (const auto [paddedRow, paddedColumn] : diagonalGhostCorners) {
            sampleAndStoreVertex(paddedRow, paddedColumn, false, false);
        }
    }

    commitContinuousHeightfieldRoofWords(output, chunk, primaryElevations, primaryTemperatures, primaryAlbedos);
    if (initializedWaterGrid) {
        detectNeighborChunkSeaIceBorders(chunk, &planetary, &explorer, radiusMeters, hintTriangleIndex,
                                         sideBordersCombinedSeaIce);
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, chunk, waterGrid);
        appendWaterHeightfieldClosureSkirts(output.wallWords, chunk, primaryElevations, primaryTemperatures,
                                            primaryAlbedos, waterGrid, sideBordersCombinedSeaIce);
    }

    // Preserve individual overhang cavity cells on intermediate continuous chunks only where gaps overlap this chunk.
    if (planetary.hasSurfaceGaps && chunk.z < 256.0f &&
        chunkMayHavePlanetarySurfaceGaps(chunk, planetary, explorer, radiusMeters, hintTriangleIndex,
                                         activeSingleTriangle)) {
        for (int row = 0; row < cellsPerSide; ++row) {
            for (int column = 0; column < cellsPerSide; ++column) {
                const glm::dvec2 chartPoint =
                    origin + (glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5) * spacingMeters;
                const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
                const auto sample =
                    usesLocalFlow
                        ? sampleSurfaceReliefDualStageWithHint(relief, direction, hintTriangleIndex,
                                                               PlanetaryCascadeEvaluationMode::BaseOnly,
                                                               highSpeedFlight, nullptr, false, activeRegionalCraters)
                        : samplePlanetarySurfaceDualStageWithHint(planetary, direction, hintTriangleIndex,
                                                                  PlanetaryCascadeEvaluationMode::BaseOnly,
                                                                  highSpeedFlight, nullptr, activeRegionalCraters);
                if (hasSurfaceGap(sample.primary.column)) {
                    const std::size_t cellIndex =
                        static_cast<std::size_t>(row) * cellsPerSurfaceChunkSide + static_cast<std::size_t>(column);
                    output.gapWords.push_back(chunk);
                    output.gapWords.emplace_back(
                        static_cast<float>(sample.primary.column.floorLayer * surfaceVoxelHeightMeters),
                        static_cast<float>(sample.primary.column.ceilingLayer * surfaceVoxelHeightMeters),
                        sample.primary.surfaceTemperatureKelvin, static_cast<float>(cellIndex));
                    const float packedGapAlbedo = packSurfaceMatteAlbedoToSafeFloat(sample.primary.matteAlbedoRgb);
                    output.gapWords.emplace_back(packedGapAlbedo, packedGapAlbedo, 0.0f, 1.0f);
                }
            }
        }
    }

    output.bakedWithNonBlockingFallback = false;
    output.bakedWithMagmaCrust = appliedAnyMagmaCrust;
    output.bakedMagmaCrustEpoch =
        appliedAnyMagmaCrust ? computeStaticChunkMagmaCrustEpoch(chunk.z, crustContext.elapsedSeconds) : 0U;
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
