#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-geometry/fn/SampleSurfaceChunkGeologicalStructure.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/PrepareRenderRegionImpactCraters.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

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
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos, glm::vec4 geologicalStructureWord) {
    output.heightfieldRoofWords.reserve(heightfieldSurfaceChunkDrawWords);
    output.heightfieldRoofWords.push_back(chunk);
    output.heightfieldRoofWords.push_back(geologicalStructureWord);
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
    auto& waterGrid = acquireThreadLocalTranslucentWaterChunkGrid();
    bool initializedWaterGrid = false;
    bool interiorFloatingSeaIceDetected = false;
    const bool includeDepositedBolideVoxels =
        chunk.z <= static_cast<float>(engine::surfaceExplorer::smallestSurfaceChunkMeters);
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
    const bool layeredSurfaceEnabled = planetary.processFields.valid;
    SurfaceChunkLayerRegimeAccumulator layerAccumulator{};
    SurfaceChunkMagmaCrustAccumulator magmaCrustAccumulator{};
    auto& regionalImpactCraters = engine::surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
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
        bool vertexAppliedMagmaCrust = false;
        AppliedMagmaCrustVertexSummary magmaCrustSummary{};
        const SurfaceMaterialSample primarySample = sampleStaticPlanetaryWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, usesLocalFlow, crustContext, spacingMeters,
            includeDepositedBolideVoxels, vertexAppliedMagmaCrust, primaryElevationMeters, activeRegionalCraters,
            ghostBorderOnly, activeSingleTriangle, ghostBorderOnly ? nullptr : &magmaCrustSummary);
        appliedAnyMagmaCrust = appliedAnyMagmaCrust || vertexAppliedMagmaCrust;
        if (!ghostBorderOnly) {
            accumulateSurfaceChunkMagmaCrustVertex(magmaCrustAccumulator, gridRow, gridColumn, magmaCrustSummary);
        }
        const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
        const auto& ocean = primarySample.oceanSurfaceDecomposition;
        if (separateTranslucentWater && !ghostBorderOnly && isFloatingSeaIceHeightfieldSample(ocean)) {
            interiorFloatingSeaIceDetected = true;
            return;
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
                primarySample, primaryElevationMeters, &waterSample, &opaqueElevationMeters);
            recordWaterIfPresent(paddedRow, paddedColumn, waterSample);
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            const bool isDrySolidLand =
                !waterSample.hasWater && !vertexAppliedMagmaCrust && primarySample.surfaceTemperatureKelvin < 700.0f;
            primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
            primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(opaqueCell);
            if (layeredSurfaceEnabled && isDrySolidLand) {
                primaryAlbedos[vertexIndex] = packSurfaceMatteAlbedoToSafeFloat(
                    primarySample.layerStack.mineralSubstrateAlbedoRgb, 0.0f,
                    std::max(opaqueCell.opticalProperties.snowIceCover, primarySample.layerStack.snowBlanketFraction));
            } else {
                primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
            }
            if (layeredSurfaceEnabled) {
                accumulateSurfaceChunkLayerVertex(layerAccumulator, gridRow, gridColumn, primarySample.layerStack,
                                                  isDrySolidLand);
            }
            return;
        }
        primaryElevations[paddedIndex] = static_cast<float>(primaryElevationMeters);
        if (interiorRow && interiorColumn) {
            const std::size_t vertexIndex =
                static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide + static_cast<std::size_t>(gridColumn);
            const float liquidWaterFraction =
                separateTranslucentWater ? 0.0f : computeSurfaceMaterialLiquidWaterFraction(primarySample);
            const ResolvedLayeredSurfaceVertexAlbedo resolvedVertexAlbedo = resolveLayeredSurfaceVertexAlbedo(
                primarySample.matteAlbedoRgb, primarySample.opticalProperties.snowIceCover, primarySample.layerStack,
                layeredSurfaceEnabled, ocean.hasWater, liquidWaterFraction, vertexAppliedMagmaCrust,
                primarySample.surfaceTemperatureKelvin);
            primaryTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
                primarySample.surfaceTemperatureKelvin, primarySample.opticalProperties,
                isAuthoritativeMoltenMagmaPlateVertex(magmaCrustSummary));
            primaryAlbedos[vertexIndex] = packSurfaceMatteAlbedoToSafeFloat(
                resolvedVertexAlbedo.albedoRgb, liquidWaterFraction, resolvedVertexAlbedo.snowIceCover);
            if (layeredSurfaceEnabled) {
                accumulateSurfaceChunkLayerVertex(layerAccumulator, gridRow, gridColumn, primarySample.layerStack,
                                                  resolvedVertexAlbedo.isDrySolidLand);
            }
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
                sampleAndStoreVertex(paddedRow, paddedColumn, interiorRow, interiorColumn);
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

    SurfaceChunkLayerSummary layerSummary{};
    const PackedSurfaceChunkLayerCoverWords packedLayerCoverWords =
        finalizeSurfaceChunkLayerCoverWords(layerAccumulator, layeredSurfaceEnabled, &layerSummary);
    writeSurfaceChunkLayerCoverPadding(packedLayerCoverWords, primaryTemperatures, primaryAlbedos);
    writeSurfaceChunkMagmaCrustPadding(magmaCrustAccumulator, primaryAlbedos);
    const glm::vec4 geologicalStructureWord = buildSurfaceChunkGeologicalStructureWord(
        chunk, planetary, explorer, radiusMeters, hintTriangleIndex, layeredSurfaceEnabled ? &layerSummary : nullptr);
    commitContinuousHeightfieldRoofWords(output, chunk, primaryElevations, primaryTemperatures, primaryAlbedos,
                                         geologicalStructureWord);
    if (initializedWaterGrid) {
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, chunk, waterGrid,
                                   &output.waterSurfaceHasDryShorelineVertex);
    }

    output.bakedWithNonBlockingFallback = false;
    output.bakedWithMagmaCrust = appliedAnyMagmaCrust;
    output.bakedMagmaCrustEpoch =
        appliedAnyMagmaCrust ? computeStaticChunkMagmaCrustEpoch(chunk.z, crustContext.elapsedSeconds) : 0U;
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
