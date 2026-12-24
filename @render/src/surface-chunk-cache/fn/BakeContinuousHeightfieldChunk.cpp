#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/PrepareRenderRegionImpactCraters.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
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
    resetContinuousHeightfieldChunkOutput(output);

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
    const ChunkMagmaCrustContext crustContext = magmaCrustOverride != nullptr
                                                    ? *magmaCrustOverride
                                                    : makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    bool appliedAnyMagmaCrust = false;
    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
    const double spacingMeters = static_cast<double>(chunk.z) / static_cast<double>(cellsPerSide);
    const glm::dvec2 origin{chunk.x, chunk.y};
    std::uint32_t hintTriangleIndex = hintSeed;
    SingleDelaunayTriangleRegion singleTriangleRegion{};
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters = nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle = nullptr;
    const auto sampleAndStoreVertex = [&](std::size_t paddedRow, std::size_t paddedColumn, bool interiorRow,
                                          bool interiorColumn) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const int gridColumn = static_cast<int>(paddedColumn) - 1;
        const bool ghostBorderOnly = !(interiorRow && interiorColumn);
        const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(gridColumn) * spacingMeters,
                                                          static_cast<double>(gridRow) * spacingMeters};
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        double primaryElevationMeters = 0.0;
        const SurfaceMaterialSample primarySample = sampleStaticPlanetaryWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, usesLocalFlow, crustContext, spacingMeters, false,
            appliedAnyMagmaCrust, primaryElevationMeters, activeRegionalCraters, ghostBorderOnly, activeSingleTriangle);
        const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
        const auto& ocean = primarySample.oceanSurfaceDecomposition;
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
                    ocean, primaryElevationMeters, primarySample.surfaceTemperatureKelvin, primarySample.matteAlbedoRgb,
                    primarySample.breakingWaveFoamFraction);
                recordWaterIfPresent(paddedRow, paddedColumn, waterSample);
                primaryElevations[paddedIndex] = static_cast<float>(
                    resolveOpaquePassElevationForTranslucentWater(primaryElevationMeters, waterSample));
                return;
            }
            double opaqueElevationMeters = primaryElevationMeters;
            const SampledSurfaceCell opaqueCell = resolveOpaquePassCellFromMaterialSample(
                primarySample, primaryElevationMeters, false, false, &waterSample, &opaqueElevationMeters);
            recordWaterIfPresent(paddedRow, paddedColumn, waterSample);
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
            primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(opaqueCell);
            primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
            return;
        }
        primaryElevations[paddedIndex] = static_cast<float>(primaryElevationMeters);
        if (interiorRow && interiorColumn) {
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            primaryTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
                primarySample.surfaceTemperatureKelvin, primarySample.opticalProperties);
            primaryAlbedos[vertexIndex] = packSurfaceMatteAlbedoToSafeFloat(
                primarySample.matteAlbedoRgb,
                separateTranslucentWater ? 0.0f : computeSurfaceMaterialLiquidWaterFraction(primarySample),
                !separateTranslucentWater && computeSurfaceMaterialContinuousWaterMeshFlag(primarySample),
                primarySample.opticalProperties.snowIceCover);
        }
    };

    const auto sampleQuadrant = [&](std::size_t rowBegin, std::size_t rowEnd, std::size_t columnBegin,
                                    std::size_t columnEnd) {
        const glm::dvec2 minimumChart =
            origin +
            glm::dvec2{static_cast<double>(columnBegin) - 1.0, static_cast<double>(rowBegin) - 1.0} * spacingMeters;
        const glm::dvec2 maximumChart =
            origin +
            glm::dvec2{static_cast<double>(columnEnd) - 1.0, static_cast<double>(rowEnd) - 1.0} * spacingMeters;
        prepareRenderChartRegionImpactCraters(planetary, explorer, radiusMeters, minimumChart, maximumChart,
                                              spacingMeters, (rowEnd - rowBegin) * (columnEnd - columnBegin),
                                              regionalImpactCraters, &hintTriangleIndex, &singleTriangleRegion);
        activeRegionalCraters = regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        activeSingleTriangle = singleTriangleRegion.valid ? &singleTriangleRegion : nullptr;
        for (std::size_t paddedRow = rowBegin; paddedRow < rowEnd && !interiorFloatingSeaIceDetected; ++paddedRow) {
            const bool interiorRow = paddedRow >= 1U && paddedRow <= cellsPerSurfaceChunkSide + 1U;
            for (std::size_t paddedColumn = columnBegin; paddedColumn < columnEnd && !interiorFloatingSeaIceDetected;
                 ++paddedColumn) {
                const bool interiorColumn = paddedColumn >= 1U && paddedColumn <= cellsPerSurfaceChunkSide + 1U;
                if (interiorRow || interiorColumn) {
                    sampleAndStoreVertex(paddedRow, paddedColumn, interiorRow, interiorColumn);
                }
            }
        }
    };
    const std::size_t segmentCount =
        (!planetary.hasImpactCraters || separateTranslucentWater || chunk.z < 4096.0f || chunk.z > 65536.0f)
            ? 1U
            : (chunk.z == 8192.0f ? 3U : 2U);
    constexpr std::array<std::size_t, 4U> twoWaySplits{0U, 10U, heightfieldPaddedVerticesPerSide, 0U};
    constexpr std::array<std::size_t, 4U> threeWaySplits{0U, 7U, 13U, heightfieldPaddedVerticesPerSide};
    const auto& splitOffsets = segmentCount == 3U ? threeWaySplits : twoWaySplits;
    for (std::size_t rowSegment = 0U; rowSegment < segmentCount && !interiorFloatingSeaIceDetected; ++rowSegment) {
        const std::size_t rowBegin = segmentCount == 1U ? 0U : splitOffsets[rowSegment];
        const std::size_t rowEnd =
            segmentCount == 1U ? heightfieldPaddedVerticesPerSide : splitOffsets[rowSegment + 1U];
        for (std::size_t columnSegment = 0U; columnSegment < segmentCount && !interiorFloatingSeaIceDetected;
             ++columnSegment) {
            const std::size_t columnBegin = segmentCount == 1U ? 0U : splitOffsets[columnSegment];
            const std::size_t columnEnd =
                segmentCount == 1U ? heightfieldPaddedVerticesPerSide : splitOffsets[columnSegment + 1U];
            sampleQuadrant(rowBegin, rowEnd, columnBegin, columnEnd);
        }
    }
    if (interiorFloatingSeaIceDetected) {
        bakeContinuousHeightfieldChunk(output, chunk, hintSeed, relief, planetary, explorer, radiusMeters,
                                       usesLocalFlow, magmaCrustOverride, false);
        return;
    }
    if (initializedWaterGrid && waterGrid.anyInteriorWater) {
        constexpr std::size_t lastPaddedIndex = heightfieldPaddedVerticesPerSide - 1U;
        for (const std::size_t paddedRow : {std::size_t{0U}, lastPaddedIndex}) {
            for (const std::size_t paddedColumn : {std::size_t{0U}, lastPaddedIndex}) {
                sampleAndStoreVertex(paddedRow, paddedColumn, false, false);
            }
        }
    }

    commitContinuousHeightfieldRoofWords(output, chunk, primaryElevations, primaryTemperatures, primaryAlbedos);
    if (initializedWaterGrid) {
        detectNeighborChunkSeaIceBorders(chunk, &planetary, &explorer, radiusMeters, hintTriangleIndex,
                                         sideBordersCombinedSeaIce);
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, chunk, waterGrid,
                                   &output.waterSurfaceHasDryShorelineVertex);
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
                const auto gapSample =
                    usesLocalFlow
                        ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex, nullptr, nullptr,
                                                      activeRegionalCraters, false, activeSingleTriangle)
                        : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex, nullptr, nullptr,
                                                         activeRegionalCraters, false, activeSingleTriangle);
                if (hasSurfaceGap(gapSample.column)) {
                    const std::size_t cellIndex =
                        static_cast<std::size_t>(row) * cellsPerSurfaceChunkSide + static_cast<std::size_t>(column);
                    output.gapWords.push_back(chunk);
                    const float packedGapTemperature = packSurfaceTemperatureAndAttributesToSafeFloat(
                        gapSample.surfaceTemperatureKelvin, gapSample.opticalProperties);
                    output.gapWords.emplace_back(
                        static_cast<float>(gapSample.column.floorLayer * surfaceVoxelHeightMeters),
                        static_cast<float>(gapSample.column.ceilingLayer * surfaceVoxelHeightMeters),
                        packedGapTemperature, static_cast<float>(cellIndex));
                    const float packedGapAlbedo = packSurfaceMatteAlbedoToSafeFloat(
                        gapSample.matteAlbedoRgb, 0.0f, false, gapSample.opticalProperties.snowIceCover);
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
