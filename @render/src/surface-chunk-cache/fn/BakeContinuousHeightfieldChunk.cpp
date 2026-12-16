#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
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

} // namespace

void bakeContinuousHeightfieldChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, std::uint32_t hintSeed,
                                    const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                                    const SurfaceExplorer& explorer, double radiusMeters, bool usesLocalFlow) {
    output.mixedRoofWords.clear();
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.wallWords.clear();
    output.roofKind = SurfaceChunkRoofKind::Heightfield;
    output.bakedWithNonBlockingFallback = false;

    constexpr std::size_t vertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    std::array<float, vertexCount + 3U> elevations{};
    std::array<float, vertexCount + 3U> temperatures{};
    std::array<float, vertexCount + 3U> packedAlbedos{};

    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    std::uint32_t hintTriangleIndex = hintSeed;
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    output.bakedWithNonBlockingFallback =
        highSpeedFlight && !hasWarmRegionalCascadeForChunk(planetary, explorer, radiusMeters, chunk);
    for (std::size_t row = 0U; row < heightfieldVerticesPerSide; ++row) {
        for (std::size_t column = 0U; column < heightfieldVerticesPerSide; ++column) {
            const std::size_t index = row * heightfieldVerticesPerSide + column;
            const glm::dvec2 offset{static_cast<double>(column) * spacingMeters,
                                    static_cast<double>(row) * spacingMeters};
            const glm::dvec2 chartPoint = origin + offset;
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
                .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = highSpeedFlight,
            };
            double continuousElevationMeters = 0.0;
            const auto sample = usesLocalFlow
                                    ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex,
                                                                  &continuousElevationMeters, &cascadeOptions)
                                    : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex,
                                                                     &continuousElevationMeters, &cascadeOptions);
            elevations[index] = static_cast<float>(continuousElevationMeters);
            temperatures[index] = sample.surfaceTemperatureKelvin;
            packedAlbedos[index] = packSurfaceMatteAlbedoToSafeFloat(sample.matteAlbedoRgb);
        }
    }

    output.heightfieldRoofWords.reserve(heightfieldSurfaceChunkDrawWords);
    output.heightfieldRoofWords.push_back(chunk);
    const auto packArray = [&](const std::array<float, vertexCount + 3U>& values) {
        for (std::size_t wordIndex = 0U; wordIndex < heightfieldVertexAttributeWords; ++wordIndex) {
            const std::size_t base = wordIndex * 4U;
            output.heightfieldRoofWords.emplace_back(values[base], values[base + 1U], values[base + 2U],
                                                     values[base + 3U]);
        }
    };
    packArray(elevations);
    packArray(temperatures);
    packArray(packedAlbedos);

    // Preserve individual overhang cavity cells on intermediate continuous chunks when gaps exist.
    if (planetary.hasSurfaceGaps && chunk.z < 256.0f) {
        for (int row = 0; row < cellsPerSide; ++row) {
            for (int column = 0; column < cellsPerSide; ++column) {
                const glm::dvec2 chartPoint =
                    origin + (glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5) * spacingMeters;
                const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
                const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
                    .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
                    .forceAuthoritativeStageB = false,
                    .allowNonBlockingVisualFallback = highSpeedFlight,
                };
                const auto sample =
                    usesLocalFlow
                        ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex, nullptr, &cascadeOptions)
                        : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex, nullptr,
                                                         &cascadeOptions);
                if (hasSurfaceGap(sample.column)) {
                    const std::size_t cellIndex =
                        static_cast<std::size_t>(row) * cellsPerSurfaceChunkSide + static_cast<std::size_t>(column);
                    output.gapWords.push_back(chunk);
                    output.gapWords.emplace_back(
                        static_cast<float>(sample.column.floorLayer * surfaceVoxelHeightMeters),
                        static_cast<float>(sample.column.ceilingLayer * surfaceVoxelHeightMeters),
                        sample.surfaceTemperatureKelvin, static_cast<float>(cellIndex));
                    output.gapWords.emplace_back(sample.matteAlbedoRgb, 1.0f);
                }
            }
        }
    }

    const std::size_t vectorWords = output.mixedRoofWords.capacity() + output.heightfieldRoofWords.capacity() +
                                    output.gapWords.capacity() + output.wallWords.capacity();
    output.estimatedBytes = sizeof(CachedSurfaceChunkGeometry) + vectorWords * sizeof(glm::vec4);
}

void appendHeightfieldSeamSkirt(std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
                                const SurfaceBorderSideDescriptor& descriptor, const SampledChunkCells* cells,
                                const SampledSurfaceCell* uniformCell, const SurfaceRelief& relief,
                                const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                double radiusMeters, bool usesLocalFlow, std::uint32_t& hintTriangleIndex,
                                const SurfaceChunkContinuousGrid* continuousGrid) {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const bool highSpeedFlight =
        explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                      explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
    const auto sampleVertex = [&](glm::ivec2 vertex, float& temperatureOut, float& packedAlbedoOut) {
        const glm::dvec2 chartPoint = origin + glm::dvec2(vertex) * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
            .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
            .forceAuthoritativeStageB = false,
            .allowNonBlockingVisualFallback = highSpeedFlight,
        };
        double continuousElevation = 0.0;
        const auto sample = usesLocalFlow ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex,
                                                                        &continuousElevation, &cascadeOptions)
                                          : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex,
                                                                           &continuousElevation, &cascadeOptions);
        temperatureOut = sample.surfaceTemperatureKelvin;
        packedAlbedoOut = packSurfaceMatteAlbedoToSafeFloat(sample.matteAlbedoRgb);
        return static_cast<float>(continuousElevation);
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
