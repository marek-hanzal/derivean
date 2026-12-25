#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::render::world {
namespace {

[[nodiscard]] bool hasWetNeighborInPaddedRing(const TranslucentWaterChunkGrid& waterGrid, std::size_t paddedRow,
                                              std::size_t paddedColumn) noexcept {
    for (std::size_t neighborRow = paddedRow - 1U; neighborRow <= paddedRow + 1U; ++neighborRow) {
        for (std::size_t neighborColumn = paddedColumn - 1U; neighborColumn <= paddedColumn + 1U; ++neighborColumn) {
            if (waterGrid.cornerHasWater[neighborRow * heightfieldPaddedVerticesPerSide + neighborColumn] != 0U) {
                return true;
            }
        }
    }
    return false;
}

void evaluateContinuousWaterVertexShelter(const TranslucentWaterChunkGrid& waterGrid, std::size_t paddedRow,
                                          std::size_t paddedColumn, float& shorelineContactOcclusionOut,
                                          float& localWaveExposureOut, float& minimumWetNeighborExposureOut) noexcept {
    int blockingCardinalCount = 0, blockingDiagonalCount = 0;
    int elevatedSolidCardinalCount = 0, elevatedSolidDiagonalCount = 0;
    minimumWetNeighborExposureOut = 1.0f;
    for (std::size_t neighborRow = paddedRow - 1U; neighborRow <= paddedRow + 1U; ++neighborRow) {
        for (std::size_t neighborColumn = paddedColumn - 1U; neighborColumn <= paddedColumn + 1U; ++neighborColumn) {
            if (neighborRow == paddedRow && neighborColumn == paddedColumn) {
                continue;
            }
            const std::size_t neighborIndex = neighborRow * heightfieldPaddedVerticesPerSide + neighborColumn;
            const bool neighborIsWet = waterGrid.cornerHasWater[neighborIndex] != 0U;
            if (waterGrid.hasCustomWaveExposure && neighborIsWet && neighborRow >= 1U &&
                neighborRow <= heightfieldVerticesPerSide && neighborColumn >= 1U &&
                neighborColumn <= heightfieldVerticesPerSide) {
                const std::size_t vertexIndex = (neighborRow - 1U) * heightfieldVerticesPerSide + neighborColumn - 1U;
                minimumWetNeighborExposureOut =
                    std::min(minimumWetNeighborExposureOut, waterGrid.waveExposureFractions[vertexIndex]);
            }
            const bool isBlockingObstacle = !neighborIsWet || waterGrid.cornerSeaIceClass[neighborIndex] == 2U;
            const bool isElevatedSolid = waterGrid.cornerSolidAboveWater[neighborIndex] != 0U;
            const bool isCardinal = (neighborRow == paddedRow || neighborColumn == paddedColumn);
            (isCardinal ? blockingCardinalCount : blockingDiagonalCount) += isBlockingObstacle ? 1 : 0;
            (isCardinal ? elevatedSolidCardinalCount : elevatedSolidDiagonalCount) += isElevatedSolid ? 1 : 0;
        }
    }
    shorelineContactOcclusionOut = std::min(0.14f * static_cast<float>(elevatedSolidCardinalCount) +
                                                0.06f * static_cast<float>(elevatedSolidDiagonalCount),
                                            0.65f);
    const float baseExposure = blockingCardinalCount >= 3 ? 0.0f : (blockingCardinalCount == 2 ? 0.25f : 1.0f);
    localWaveExposureOut = blockingCardinalCount >= 2
                               ? baseExposure
                               : std::clamp((blockingCardinalCount == 1 ? 0.65f : 1.0f) -
                                                0.05f * static_cast<float>(blockingDiagonalCount),
                                            0.0f, 1.0f);
}

} // namespace

void recordTranslucentWaterGridSample(TranslucentWaterChunkGrid& gridInOut, std::size_t paddedRow,
                                      std::size_t paddedColumn, const TranslucentWaterSample& waterSample) noexcept {
    const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
    const bool interiorVertex = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide && paddedColumn >= 1U &&
                                paddedColumn <= heightfieldVerticesPerSide;
    const bool isFloatingIce =
        waterSample.hasWater && waterSample.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold;
    if (waterSample.hasWater) {
        gridInOut.cornerHasWater[paddedIndex] = 1U;
        gridInOut.cornerHasKnownWaterElevation[paddedIndex] = 1U;
        gridInOut.waterSurfaceElevationsMeters[paddedIndex] =
            static_cast<float>(waterSample.liquidWaterElevationMeters);
        gridInOut.wetElevationSumMeters += waterSample.liquidWaterElevationMeters;
        ++gridInOut.wetElevationSampleCount;
        if (interiorVertex) {
            gridInOut.anyInteriorWater = true;
        }
    } else if (waterSample.hasNearbyWaterSurface) {
        gridInOut.cornerHasKnownWaterElevation[paddedIndex] = 1U;
        gridInOut.waterSurfaceElevationsMeters[paddedIndex] =
            static_cast<float>(waterSample.liquidWaterElevationMeters);
    }
    if (isFloatingIce || (!waterSample.hasWater &&
                          waterSample.solidBedElevationMeters > waterSample.liquidWaterElevationMeters + 0.15)) {
        gridInOut.cornerSolidAboveWater[paddedIndex] = 1U;
    }
    if (waterSample.inSeaIceZone) {
        gridInOut.cornerSeaIceClass[paddedIndex] = isFloatingIce ? 2U : 1U;
    }
    if (interiorVertex) {
        const std::size_t vertexIndex = (paddedRow - 1U) * heightfieldVerticesPerSide + (paddedColumn - 1U);
        gridInOut.breakingFoamFractions[vertexIndex] = waterSample.hasWater ? waterSample.breakingFoamFraction : 0.0f;
        const float exposure = waterSample.hasWater ? std::clamp(waterSample.waveExposureFraction, 0.0f, 1.0f) : 0.0f;
        gridInOut.waveExposureFractions[vertexIndex] = exposure;
        if (waterSample.hasWater && exposure < 0.999f) {
            gridInOut.hasCustomWaveExposure = true;
        }
        gridInOut.opticalDepthHintsMeters[vertexIndex] =
            waterSample.hasWater ? static_cast<float>(std::max(0.0, waterSample.waterDepthMeters)) : 0.0f;
        gridInOut.velocityEastChartMetersPerSecond[vertexIndex] =
            waterSample.hasWater ? waterSample.velocityEastChartMetersPerSecond : 0.0f;
        gridInOut.velocitySouthChartMetersPerSecond[vertexIndex] =
            waterSample.hasWater ? waterSample.velocitySouthChartMetersPerSecond : 0.0f;
    }
}

float resolveFinalizedTranslucentWaterElevations(
    const TranslucentWaterChunkGrid& waterGrid,
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U>& finalizedElevationsOut,
    float fallbackElevationOverrideMeters, bool hasFallbackElevationOverride) noexcept {
    float fallbackWaterElevationMeters = hasFallbackElevationOverride ? fallbackElevationOverrideMeters : 0.0f;
    if (waterGrid.wetElevationSampleCount > 0U) {
        fallbackWaterElevationMeters = static_cast<float>(waterGrid.wetElevationSumMeters /
                                                          static_cast<double>(waterGrid.wetElevationSampleCount));
    } else {
        double knownElevationSum = 0.0;
        std::uint32_t knownElevationCount = 0U;
        for (std::size_t index = 0U; index < TranslucentWaterChunkGrid::paddedCornerCount; ++index) {
            if (waterGrid.cornerHasKnownWaterElevation[index] != 0U) {
                knownElevationSum += static_cast<double>(waterGrid.waterSurfaceElevationsMeters[index]);
                ++knownElevationCount;
            }
        }
        if (knownElevationCount > 0U) {
            fallbackWaterElevationMeters =
                static_cast<float>(knownElevationSum / static_cast<double>(knownElevationCount));
        }
    }
    finalizedElevationsOut.fill(0.0f);
    for (std::size_t index = 0U; index < TranslucentWaterChunkGrid::paddedCornerCount; ++index) {
        finalizedElevationsOut[index] = waterGrid.cornerHasKnownWaterElevation[index] != 0U
                                            ? waterGrid.waterSurfaceElevationsMeters[index]
                                            : fallbackWaterElevationMeters;
    }
    return fallbackWaterElevationMeters;
}

void appendPackedWaterScalarWords(std::vector<glm::vec4>& destinationOut, const float* scalarValues,
                                  std::size_t wordCount) {
    for (std::size_t wordIndex = 0U; wordIndex < wordCount; ++wordIndex) {
        const std::size_t baseIndex = wordIndex * 4U;
        destinationOut.emplace_back(scalarValues[baseIndex], scalarValues[baseIndex + 1U], scalarValues[baseIndex + 2U],
                                    scalarValues[baseIndex + 3U]);
    }
}

void bakeWaterSurfaceChunkWords(std::vector<glm::vec4>& destinationOut, glm::vec4 chunk,
                                const TranslucentWaterChunkGrid& waterGrid, bool* hasDryShorelineVertexOut) {
    destinationOut.clear();
    if (hasDryShorelineVertexOut != nullptr) {
        *hasDryShorelineVertexOut = false;
    }
    if (!waterGrid.anyInteriorWater) {
        return;
    }
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U> finalElevations{};
    static_cast<void>(resolveFinalizedTranslucentWaterElevations(waterGrid, finalElevations));
    bool hasDryShorelineVertex = false;
    std::array<float, TranslucentWaterChunkGrid::interiorVertexCount + 3U> packedAttributes{};
    for (std::size_t gridRow = 0U; gridRow < heightfieldVerticesPerSide; ++gridRow) {
        for (std::size_t gridColumn = 0U; gridColumn < heightfieldVerticesPerSide; ++gridColumn) {
            const std::size_t paddedRow = gridRow + 1U;
            const std::size_t paddedColumn = gridColumn + 1U;
            const std::size_t vertexIndex = gridRow * heightfieldVerticesPerSide + gridColumn;
            const bool vertexIsWet =
                waterGrid.cornerHasWater[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn] != 0U;
            const bool nearWater = vertexIsWet || hasWetNeighborInPaddedRing(waterGrid, paddedRow, paddedColumn);
            const float waterPresenceWeight = nearWater ? 1.0f : 0.0f;
            hasDryShorelineVertex = hasDryShorelineVertex || (waterPresenceWeight < 0.995f);
            float shorelineContactOcclusion = 0.0f, localWaveExposure = 1.0f;
            if (nearWater) {
                float minimumWetNeighborExposure = 1.0f;
                evaluateContinuousWaterVertexShelter(waterGrid, paddedRow, paddedColumn, shorelineContactOcclusion,
                                                     localWaveExposure, minimumWetNeighborExposure);
                if (waterGrid.hasCustomWaveExposure) {
                    localWaveExposure =
                        std::min(localWaveExposure, vertexIsWet ? waterGrid.waveExposureFractions[vertexIndex]
                                                                : minimumWetNeighborExposure);
                }
            }
            const float opticalDepthMeters = vertexIsWet ? waterGrid.opticalDepthHintsMeters[vertexIndex] : 0.0f;
            const float normalizedShoalDepth = std::clamp(opticalDepthMeters / 0.18f, 0.0f, 1.0f);
            const float shoalFoamTaper =
                normalizedShoalDepth * normalizedShoalDepth * (3.0f - 2.0f * normalizedShoalDepth);
            const float taperedBreakingFoam =
                vertexIsWet ? (waterGrid.breakingFoamFractions[vertexIndex] * shoalFoamTaper) : 0.0f;
            packedAttributes[vertexIndex] =
                packWaterSurfaceAttributesToSafeFloat(taperedBreakingFoam, waterPresenceWeight,
                                                      shorelineContactOcclusion, localWaveExposure, opticalDepthMeters);
        }
    }
    std::array<float, waterSurfaceVelocityWords * 4U> packedVelocityPairs{};
    const float zeroVelocityPair = packWaterSurfaceVelocityPair(0.0f, 0.0f, 0.0f, 0.0f);
    packedVelocityPairs.fill(zeroVelocityPair);
    for (std::size_t pairIndex = 0U; pairIndex < waterSurfaceVelocityPairScalars; ++pairIndex) {
        const std::size_t evenVertexIndex = pairIndex * 2U;
        const std::size_t oddVertexIndex = evenVertexIndex + 1U;
        const bool hasOddVertex = oddVertexIndex < TranslucentWaterChunkGrid::interiorVertexCount;
        packedVelocityPairs[pairIndex] = packWaterSurfaceVelocityPair(
            waterGrid.velocityEastChartMetersPerSecond[evenVertexIndex],
            waterGrid.velocitySouthChartMetersPerSecond[evenVertexIndex],
            hasOddVertex ? waterGrid.velocityEastChartMetersPerSecond[oddVertexIndex] : 0.0f,
            hasOddVertex ? waterGrid.velocitySouthChartMetersPerSecond[oddVertexIndex] : 0.0f);
    }
    if (hasDryShorelineVertexOut != nullptr) {
        *hasDryShorelineVertexOut = hasDryShorelineVertex;
    }
    destinationOut.reserve(waterSurfaceChunkDrawWords);
    destinationOut.push_back(chunk);
    appendPackedWaterScalarWords(destinationOut, finalElevations.data(), heightfieldPaddedElevationWords);
    appendPackedWaterScalarWords(destinationOut, packedAttributes.data(), heightfieldVertexAttributeWords);
    appendPackedWaterScalarWords(destinationOut, packedVelocityPairs.data(), waterSurfaceVelocityWords);
}

} // namespace derivean::render::world
