#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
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
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos) {
    output.heightfieldRoofWords.reserve(heightfieldSurfaceChunkDrawWords);
    output.heightfieldRoofWords.push_back(chunk);
    output.heightfieldRoofWords.emplace_back(0.0f, 0.0f, 0.0f, 0.0f);
    packScalarGridWords(output.heightfieldRoofWords, primaryElevations, heightfieldPaddedElevationWords);
    packScalarGridWords(output.heightfieldRoofWords, primaryTemperatures, heightfieldVertexAttributeWords);
    packScalarGridWords(output.heightfieldRoofWords, primaryAlbedos, heightfieldVertexAttributeWords);
    output.heightfieldRoofWords.resize(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
}

void bakeContinuousHeightfieldChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, std::uint32_t hintSeed,
                                    const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                                    const SurfaceExplorer& explorer, double radiusMeters, bool usesLocalFlow,
                                    const ChunkMagmaCrustContext* magmaCrustOverride) {
    output.mixedRoofWords.clear();
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.wallWords.clear();
    output.roofKind = SurfaceChunkRoofKind::Heightfield;
    output.bakedMagmaCrustEpoch = 0U;
    output.bakedWithNonBlockingFallback = false;
    output.bakedWithMagmaCrust = false;

    constexpr std::size_t paddedElevationCount = heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide;
    constexpr std::size_t vertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    std::array<float, paddedElevationCount + 3U> primaryElevations{};
    std::array<float, vertexCount + 3U> primaryTemperatures{};
    std::array<float, vertexCount + 3U> primaryAlbedos{};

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

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            if (!interiorRow && !interiorColumn) {
                continue;
            }
            const bool ghostBorderOnly = !(interiorRow && interiorColumn);
            const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(gridColumn) * spacingMeters,
                                                              static_cast<double>(gridRow) * spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            const auto sample = sampleStaticPlanetaryDualStageWithMagmaCrust(
                relief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::BaseOnly,
                highSpeedFlight, usesLocalFlow, crustContext, spacingMeters, false, appliedAnyMagmaCrust,
                activeRegionalCraters, ghostBorderOnly, activeSingleTriangle);
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            primaryElevations[paddedIndex] = static_cast<float>(sample.primaryElevationMeters);
            if (interiorRow && interiorColumn) {
                const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                static_cast<std::size_t>(gridColumn);
                primaryTemperatures[vertexIndex] = sample.primary.surfaceTemperatureKelvin;
                primaryAlbedos[vertexIndex] = packSurfaceMatteAlbedoToSafeFloat(
                    sample.primary.matteAlbedoRgb, computeSurfaceMaterialLiquidWaterFraction(sample.primary),
                    computeSurfaceMaterialContinuousWaterMeshFlag(sample.primary));
            }
        }
    }

    commitContinuousHeightfieldRoofWords(output, chunk, primaryElevations, primaryTemperatures, primaryAlbedos);

    // Preserve individual overhang cavity cells on intermediate continuous chunks when gaps exist.
    if (planetary.hasSurfaceGaps && chunk.z < 256.0f) {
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
                    output.gapWords.emplace_back(sample.primary.matteAlbedoRgb, 1.0f);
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

void appendHeightfieldSeamSkirt(std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
                                const SurfaceBorderSideDescriptor& descriptor, const SampledChunkCells* cells,
                                const SampledSurfaceCell* uniformCell, const SurfaceRelief& relief,
                                const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                double radiusMeters, bool usesLocalFlow, std::uint32_t& hintTriangleIndex,
                                const SurfaceChunkContinuousGrid* continuousGrid,
                                const ChunkMagmaCrustContext* magmaCrustOverride,
                                const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters) {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const bool highSpeedFlight = isHighSpeedSurfaceFlight(explorer);
    const ChunkMagmaCrustContext crustContext = magmaCrustOverride != nullptr
                                                    ? *magmaCrustOverride
                                                    : makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    bool unusedAppliedCrust = false;
    const auto sampleVertex = [&](glm::ivec2 vertex, float& temperatureOut, float& packedAlbedoOut) {
        const glm::dvec2 chartPoint = origin + glm::dvec2(vertex) * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const auto sample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::StageCOnly,
            highSpeedFlight, usesLocalFlow, crustContext, spacingMeters * 2.0, false, unusedAppliedCrust,
            regionalImpactCraters);
        temperatureOut = sample.primary.surfaceTemperatureKelvin;
        packedAlbedoOut = packSurfaceMatteAlbedoToSafeFloat(
            sample.primary.matteAlbedoRgb, computeSurfaceMaterialLiquidWaterFraction(sample.primary),
            computeSurfaceMaterialContinuousWaterMeshFlag(sample.primary));
        return static_cast<float>(sample.primaryElevationMeters);
    };

    int insideIndex = descriptor.insideStartIndex;
    for (int offset = 0; offset < cellsPerSide; offset += 2) {
        const glm::ivec2 firstCorner = descriptor.startVertex + offset * descriptor.tangentDirection;
        const glm::ivec2 middleCorner = firstCorner + descriptor.tangentDirection;
        const glm::ivec2 lastCorner = firstCorner + 2 * descriptor.tangentDirection;
        float firstTemperature = 0.0f;
        float firstAlbedo = 0.0f;
        float lastTemperature = 0.0f;
        float lastAlbedo = 0.0f;
        const float firstElevation = sampleVertex(firstCorner, firstTemperature, firstAlbedo);
        const float lastElevation = sampleVertex(lastCorner, lastTemperature, lastAlbedo);
        const float middleElevation = 0.5f * (firstElevation + lastElevation);
        const float neighborTemperature = 0.5f * (firstTemperature + lastTemperature);

        const auto emitHalfSkirt = [&](glm::ivec2 segmentStart, glm::ivec2 segmentEnd, float seamStartElevation,
                                       float seamEndElevation, const SampledSurfaceCell& insideCell) {
            const float roofElevation = static_cast<float>(surfaceVoxelColumnElevationMeters(insideCell.column));
            const float insideAlbedo = insideCell.packedMatteAlbedo != 0.0f
                                           ? insideCell.packedMatteAlbedo
                                           : packSurfaceMatteAlbedoToSafeFloat(insideCell.matteAlbedoRgb);
            if (isPackedSurfaceContinuousLiquidWaterMesh(insideAlbedo)) {
                return;
            }
            const glm::vec2 slope = continuousGrid != nullptr
                                        ? 0.5f * (continuousGrid->evaluateCornerSlope(segmentStart) +
                                                  continuousGrid->evaluateCornerSlope(segmentEnd))
                                        : glm::vec2{0.0f, 0.0f};
            const glm::vec4 forwardGeomorph{seamStartElevation, seamEndElevation, slope.x, slope.y};
            const glm::vec4 reverseGeomorph{seamEndElevation, seamStartElevation, slope.x, slope.y};
            if (roofElevation > std::min(seamStartElevation, seamEndElevation)) {
                appendSlopedSurfaceWallPacked(
                    wallWords, chunk, segmentStart, segmentEnd, std::min(roofElevation, seamStartElevation),
                    std::min(roofElevation, seamEndElevation), roofElevation, roofElevation,
                    insideCell.surfaceTemperatureKelvin, insideAlbedo, false, &forwardGeomorph);
            }
            if (std::max(seamStartElevation, seamEndElevation) > roofElevation) {
                appendSlopedSurfaceWallPacked(wallWords, chunk, segmentEnd, segmentStart, roofElevation, roofElevation,
                                              std::max(roofElevation, seamEndElevation),
                                              std::max(roofElevation, seamStartElevation), neighborTemperature,
                                              firstAlbedo, false, &reverseGeomorph);
            }
        };
        const SampledSurfaceCell& firstInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(firstCorner, middleCorner, firstElevation, middleElevation, firstInside);
        insideIndex += descriptor.insideStride;
        const SampledSurfaceCell& secondInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(middleCorner, lastCorner, middleElevation, lastElevation, secondInside);
        insideIndex += descriptor.insideStride;
    }
}

} // namespace derivean::render::world
