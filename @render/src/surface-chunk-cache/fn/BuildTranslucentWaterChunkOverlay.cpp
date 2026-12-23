#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::render::world {
namespace {

template <std::size_t elementCount>
void appendPackedQuadWords(std::vector<glm::vec4>& destination, const std::array<float, elementCount>& values,
                           std::size_t wordCount) {
    for (std::size_t wordIndex = 0U; wordIndex < wordCount; ++wordIndex) {
        const std::size_t baseIndex = wordIndex * 4U;
        destination.emplace_back(values[baseIndex], values[baseIndex + 1U], values[baseIndex + 2U],
                                 values[baseIndex + 3U]);
    }
}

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

} // namespace

void recordTranslucentWaterGridSample(TranslucentWaterChunkGrid& gridInOut, std::size_t paddedRow,
                                      std::size_t paddedColumn, const TranslucentWaterSample& waterSample) noexcept {
    const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
    const bool interiorVertex = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide && paddedColumn >= 1U &&
                                paddedColumn <= heightfieldVerticesPerSide;
    if (waterSample.hasWater) {
        gridInOut.cornerHasWater[paddedIndex] = 1U;
        gridInOut.cornerHasKnownWaterElevation[paddedIndex] = 1U;
        gridInOut.waterSurfaceElevationsMeters[paddedIndex] =
            static_cast<float>(waterSample.liquidWaterElevationMeters);
        gridInOut.wetElevationSumMeters += waterSample.liquidWaterElevationMeters;
        ++gridInOut.wetElevationSampleCount;
        if (interiorVertex) {
            gridInOut.anyInteriorWater = true;
            gridInOut.wetTemperatureSumKelvin += static_cast<double>(waterSample.waterTemperatureKelvin);
            ++gridInOut.wetTemperatureSampleCount;
        }
    } else if (waterSample.hasNearbyWaterSurface) {
        gridInOut.cornerHasKnownWaterElevation[paddedIndex] = 1U;
        gridInOut.waterSurfaceElevationsMeters[paddedIndex] =
            static_cast<float>(waterSample.liquidWaterElevationMeters);
    }
    if (waterSample.inSeaIceZone) {
        const bool isFloatingIce = waterSample.effectiveSeaIceBlend >= floatingSeaIceOpaquePassThreshold;
        gridInOut.cornerSeaIceClass[paddedIndex] = isFloatingIce ? 2U : 1U;
        if (isFloatingIce) {
            gridInOut.anySeaIceCorner = true;
        }
    }
    if (interiorVertex) {
        const std::size_t vertexIndex = (paddedRow - 1U) * heightfieldVerticesPerSide + (paddedColumn - 1U);
        gridInOut.breakingFoamFractions[vertexIndex] = waterSample.hasWater ? waterSample.breakingFoamFraction : 0.0f;
        gridInOut.waterTemperaturesKelvin[vertexIndex] = waterSample.waterTemperatureKelvin;
        gridInOut.opticalDepthHintsMeters[vertexIndex] =
            waterSample.hasWater ? static_cast<float>(std::max(0.0, waterSample.waterDepthMeters)) : 0.0f;
    }
}

void recordTranslucentWaterInteriorCellPresence(TranslucentWaterChunkGrid& gridInOut, std::size_t cellRow,
                                                std::size_t cellColumn,
                                                const TranslucentWaterSample& waterSample) noexcept {
    if (!waterSample.hasWater) {
        return;
    }
    gridInOut.anyInteriorWater = true;
    gridInOut.wetElevationSumMeters += waterSample.liquidWaterElevationMeters;
    ++gridInOut.wetElevationSampleCount;
    gridInOut.wetTemperatureSumKelvin += static_cast<double>(waterSample.waterTemperatureKelvin);
    ++gridInOut.wetTemperatureSampleCount;
    for (std::size_t rowOffset = 0U; rowOffset <= 1U; ++rowOffset) {
        for (std::size_t columnOffset = 0U; columnOffset <= 1U; ++columnOffset) {
            const std::size_t vertexIndex =
                (cellRow + rowOffset) * heightfieldVerticesPerSide + (cellColumn + columnOffset);
            gridInOut.interiorCellWaterPresence[vertexIndex] = 1U;
        }
    }
}

void bakeWaterSurfaceChunkWords(std::vector<glm::vec4>& destinationOut, glm::vec4 chunk,
                                const TranslucentWaterChunkGrid& waterGrid) {
    destinationOut.clear();
    if (!waterGrid.anyInteriorWater) {
        return;
    }
    float fallbackWaterElevationMeters = 0.0f;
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
    const float fallbackWaterTemperatureKelvin =
        waterGrid.wetTemperatureSampleCount > 0U
            ? static_cast<float>(waterGrid.wetTemperatureSumKelvin /
                                 static_cast<double>(waterGrid.wetTemperatureSampleCount))
            : 288.0f;

    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U> finalElevations{};
    for (std::size_t index = 0U; index < TranslucentWaterChunkGrid::paddedCornerCount; ++index) {
        finalElevations[index] = waterGrid.cornerHasKnownWaterElevation[index] != 0U
                                     ? waterGrid.waterSurfaceElevationsMeters[index]
                                     : fallbackWaterElevationMeters;
    }

    std::array<float, TranslucentWaterChunkGrid::interiorVertexCount + 3U> packedAttributes{};
    for (std::size_t gridRow = 0U; gridRow < heightfieldVerticesPerSide; ++gridRow) {
        const std::size_t paddedRow = gridRow + 1U;
        for (std::size_t gridColumn = 0U; gridColumn < heightfieldVerticesPerSide; ++gridColumn) {
            const std::size_t paddedColumn = gridColumn + 1U;
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const std::size_t vertexIndex = gridRow * heightfieldVerticesPerSide + gridColumn;
            const bool vertexIsWet = waterGrid.cornerHasWater[paddedIndex] != 0U;
            const bool nearWater = vertexIsWet || waterGrid.interiorCellWaterPresence[vertexIndex] != 0U ||
                                   hasWetNeighborInPaddedRing(waterGrid, paddedRow, paddedColumn);
            const float waterPresenceWeight = nearWater ? 1.0f : 0.0f;
            const float breakingFoam = vertexIsWet ? waterGrid.breakingFoamFractions[vertexIndex] : 0.0f;
            const float temperatureKelvin =
                vertexIsWet ? waterGrid.waterTemperaturesKelvin[vertexIndex] : fallbackWaterTemperatureKelvin;
            const float opticalDepthHintMeters = vertexIsWet ? waterGrid.opticalDepthHintsMeters[vertexIndex] : 0.0f;
            packedAttributes[vertexIndex] = packWaterSurfaceAttributesToSafeFloat(
                breakingFoam, waterPresenceWeight, temperatureKelvin, opticalDepthHintMeters);
        }
    }

    destinationOut.reserve(waterSurfaceChunkDrawWords);
    destinationOut.push_back(chunk);
    appendPackedQuadWords(destinationOut, finalElevations, heightfieldPaddedElevationWords);
    appendPackedQuadWords(destinationOut, packedAttributes, heightfieldVertexAttributeWords);
}

void lowerSeaIceBoundaryMixedChunkCorners(SurfaceChunkContinuousGrid& continuousGridInOut,
                                          const TranslucentWaterChunkGrid& waterGrid) noexcept {
    if (!waterGrid.anySeaIceCorner) {
        return;
    }
    const auto originalElevations = continuousGridInOut.cornerElevationsMeters;
    for (std::size_t paddedRow = 1U; paddedRow <= heightfieldVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 1U; paddedColumn <= heightfieldVerticesPerSide; ++paddedColumn) {
            const std::size_t centerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            if (waterGrid.cornerSeaIceClass[centerIndex] != 2U) {
                continue;
            }
            bool touchesOpenWater = false;
            float minimumOpenWaterElevation = originalElevations[centerIndex];
            for (int deltaRow = -1; deltaRow <= 1; ++deltaRow) {
                for (int deltaColumn = -1; deltaColumn <= 1; ++deltaColumn) {
                    if (deltaRow == 0 && deltaColumn == 0) {
                        continue;
                    }
                    const std::size_t neighborIndex =
                        static_cast<std::size_t>(static_cast<int>(paddedRow) + deltaRow) *
                            heightfieldPaddedVerticesPerSide +
                        static_cast<std::size_t>(static_cast<int>(paddedColumn) + deltaColumn);
                    if (waterGrid.cornerSeaIceClass[neighborIndex] == 1U) {
                        touchesOpenWater = true;
                        minimumOpenWaterElevation =
                            std::min(minimumOpenWaterElevation, originalElevations[neighborIndex]);
                    }
                }
            }
            if (touchesOpenWater) {
                continuousGridInOut.cornerElevationsMeters[centerIndex] = minimumOpenWaterElevation;
            }
        }
    }
}

void bakeUniformWaterSurfaceChunkWords(std::vector<glm::vec4>& destinationOut, glm::vec4 chunk,
                                       double liquidWaterElevationMeters, float waterTemperatureKelvin,
                                       double opticalDepthHintMeters, float breakingFoamFraction) {
    destinationOut.clear();
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U> uniformElevations{};
    std::fill_n(uniformElevations.begin(), TranslucentWaterChunkGrid::paddedCornerCount,
                static_cast<float>(liquidWaterElevationMeters));
    const float packedAttribute = packWaterSurfaceAttributesToSafeFloat(
        breakingFoamFraction, 1.0f, waterTemperatureKelvin, static_cast<float>(std::max(0.0, opticalDepthHintMeters)));
    std::array<float, TranslucentWaterChunkGrid::interiorVertexCount + 3U> uniformAttributes{};
    std::fill_n(uniformAttributes.begin(), TranslucentWaterChunkGrid::interiorVertexCount, packedAttribute);

    destinationOut.reserve(waterSurfaceChunkDrawWords);
    destinationOut.push_back(chunk);
    appendPackedQuadWords(destinationOut, uniformElevations, heightfieldPaddedElevationWords);
    appendPackedQuadWords(destinationOut, uniformAttributes, heightfieldVertexAttributeWords);
}

} // namespace derivean::render::world
