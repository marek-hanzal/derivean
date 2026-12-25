#pragma once

#include "planet-surface/schema/RockFormationTileDrawBatch.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::world {

// Two float4 words (32 bytes) per 3D rock-formation vertex:
//   Word 0: (chartEastMeters, elevationMeters, chartSouthMeters, roofOcclusion)
//   Word 1: (octahedralNormalEast, octahedralNormalSouth, packedTemperatureAndAttributes, packedAlbedoAndSnow)
inline constexpr std::uint32_t wordsPerRockFormationGpuVertex = 2U;
inline constexpr double rockFormationEarlyZRingBucketMeters = 16.0;

// Orders resident tiles into coarse front-to-back distance rings for Early-Z while keeping tile order stable across
// small camera steps so steady/gliding views avoid spurious GPU buffer re-uploads.
inline void sortVisibleRockFormationMeshesForEarlyZ(
    std::vector<std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>>& visibleMeshes,
    glm::dvec2 observerChartMeters) noexcept {
    const auto computeRingBucket = [observerChartMeters](
                                       const engine::surfaceRockFormations::RockFormationTileMesh& mesh) noexcept {
        const glm::dvec2 tileCenter =
            mesh.tileOriginChartMeters + glm::dvec2{0.5 * engine::surfaceRockFormations::rockFormationTileSizeMeters};
        return static_cast<std::uint32_t>(
            std::floor(glm::length(tileCenter - observerChartMeters) / rockFormationEarlyZRingBucketMeters));
    };
    std::ranges::sort(visibleMeshes, [&](const auto& first, const auto& second) noexcept {
        const std::uint32_t firstBucket = computeRingBucket(*first);
        const std::uint32_t secondBucket = computeRingBucket(*second);
        if (firstBucket != secondBucket) {
            return firstBucket < secondBucket;
        }
        if (first->tileOriginChartMeters.y != second->tileOriginChartMeters.y) {
            return first->tileOriginChartMeters.y < second->tileOriginChartMeters.y;
        }
        return first->tileOriginChartMeters.x < second->tileOriginChartMeters.x;
    });
}

// Encodes a 3D chart-space unit normal onto [-1, 1]^2 via octahedral mapping (Cigolle et al. 2014; docs/credits.md).
[[nodiscard]] inline glm::vec2 encodeOctahedralChartUnitNormal(glm::vec3 unitNormalChart) noexcept {
    const float lengthSquared = glm::dot(unitNormalChart, unitNormalChart);
    const glm::vec3 normalized = (std::isfinite(lengthSquared) && lengthSquared > 1.0e-12f)
                                     ? (unitNormalChart / std::sqrt(lengthSquared))
                                     : glm::vec3{0.0f, 1.0f, 0.0f};
    const float inverseAbsoluteSum =
        1.0f / std::max(std::abs(normalized.x) + std::abs(normalized.y) + std::abs(normalized.z), 1.0e-7f);
    float encodedEast = normalized.x * inverseAbsoluteSum;
    float encodedSouth = normalized.z * inverseAbsoluteSum;
    if (normalized.y < 0.0f) {
        const float foldedEast = (1.0f - std::abs(encodedSouth)) * (encodedEast >= 0.0f ? 1.0f : -1.0f);
        const float foldedSouth = (1.0f - std::abs(encodedEast)) * (encodedSouth >= 0.0f ? 1.0f : -1.0f);
        encodedEast = foldedEast;
        encodedSouth = foldedSouth;
    }
    return {encodedEast, encodedSouth};
}

[[nodiscard]] inline glm::vec4 packRockFormationTileGeologicalStructure(
    const engine::surfaceRockFormations::RockFormationTileMesh& mesh) noexcept {
    return packSurfaceChunkGeologicalStructureWord(UnpackedSurfaceChunkGeologicalStructure{
        .strikeEastSouthChart = {mesh.strikeEastChart, mesh.strikeSouthChart},
        .sedimentaryBeddingWeight = mesh.sedimentaryBeddingWeight,
        .columnarBasaltWeight = mesh.columnarBasaltWeight,
        .metamorphicFoliationWeight = mesh.metamorphicFoliationWeight,
        .evaporitePolygonsWeight = mesh.evaporitePolygonsWeight,
        .strikeCoherence = mesh.strikeCoherence,
        .beddingDipRadians = mesh.beddingDipRadians,
    });
}

inline void packRockFormationTileGpuVertices(const engine::surfaceRockFormations::RockFormationTileMesh& mesh,
                                             glm::vec4* destinationWords) noexcept {
    const std::size_t vertexCount = mesh.chartPositionsMeters.size();
    for (std::size_t vertexIndex = 0U; vertexIndex < vertexCount; ++vertexIndex) {
        const glm::dvec3 positionMeters = mesh.chartPositionsMeters[vertexIndex];
        const glm::vec3 unitNormalChart = vertexIndex < mesh.unitNormalsChart.size()
                                              ? mesh.unitNormalsChart[vertexIndex]
                                              : glm::vec3{0.0f, 1.0f, 0.0f};
        const glm::vec3 matteAlbedoRgb = vertexIndex < mesh.matteAlbedoRgb.size() ? mesh.matteAlbedoRgb[vertexIndex]
                                                                                  : glm::vec3{0.30f, 0.27f, 0.23f};
        const float roofOcclusion =
            vertexIndex < mesh.roofOcclusion.size() ? std::clamp(mesh.roofOcclusion[vertexIndex], 0.0f, 1.0f) : 0.0f;
        const float surfaceTemperatureKelvin =
            vertexIndex < mesh.surfaceTemperatureKelvin.size() ? mesh.surfaceTemperatureKelvin[vertexIndex] : 280.0f;
        const engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties =
            vertexIndex < mesh.opticalProperties.size() ? mesh.opticalProperties[vertexIndex]
                                                        : engine::surfaceExplorer::SurfaceOpticalProperties{};

        const glm::vec2 octahedralNormal = encodeOctahedralChartUnitNormal(unitNormalChart);
        const float packedTemperatureWord =
            packSurfaceTemperatureAndAttributesToSafeFloat(surfaceTemperatureKelvin, opticalProperties);
        const float packedAlbedoWord =
            packSurfaceMatteAlbedoToSafeFloat(matteAlbedoRgb, 0.0f, opticalProperties.snowIceCover);

        const std::size_t baseWordIndex = vertexIndex * wordsPerRockFormationGpuVertex;
        destinationWords[baseWordIndex] = {
            static_cast<float>(positionMeters.x),
            static_cast<float>(positionMeters.y),
            static_cast<float>(positionMeters.z),
            roofOcclusion,
        };
        destinationWords[baseWordIndex + 1U] = {
            octahedralNormal.x,
            octahedralNormal.y,
            packedTemperatureWord,
            packedAlbedoWord,
        };
    }
}

[[nodiscard]] inline bool computeRockFormationBufferByteCounts(
    std::span<const std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>> visibleMeshes,
    std::uint32_t& vertexByteCountOut, std::uint32_t& indexByteCountOut, bool& useSixteenBitIndicesOut) noexcept {
    std::size_t totalVertexCount = 0U;
    std::size_t totalIndexCount = 0U;
    bool allTilesFitSixteenBit = true;
    for (const auto& mesh : visibleMeshes) {
        totalVertexCount += mesh->chartPositionsMeters.size();
        totalIndexCount += mesh->triangleIndices.size();
        if (mesh->chartPositionsMeters.size() > 65'535U) {
            allTilesFitSixteenBit = false;
        }
    }
    const std::size_t vertexBytes =
        totalVertexCount * static_cast<std::size_t>(wordsPerRockFormationGpuVertex) * sizeof(glm::vec4);
    const std::size_t indexBytes =
        totalIndexCount * (allTilesFitSixteenBit ? sizeof(std::uint16_t) : sizeof(std::uint32_t));
    if (vertexBytes == 0U || indexBytes == 0U || vertexBytes > 0x3FFFFFFFU || indexBytes > 0x3FFFFFFFU) {
        vertexByteCountOut = 0U;
        indexByteCountOut = 0U;
        useSixteenBitIndicesOut = false;
        return false;
    }
    vertexByteCountOut = static_cast<std::uint32_t>(vertexBytes);
    indexByteCountOut = static_cast<std::uint32_t>(indexBytes);
    useSixteenBitIndicesOut = allTilesFitSixteenBit;
    return true;
}

[[nodiscard]] inline std::uint32_t stageRockFormationTilesToMappedBuffers(
    std::span<const std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>> visibleMeshes,
    glm::vec4* mappedVertices, void* mappedIndicesRaw, bool useSixteenBitIndices,
    std::vector<RockFormationTileDrawBatch>& drawBatchesOut) {
    drawBatchesOut.clear();
    drawBatchesOut.reserve(visibleMeshes.size());
    std::uint32_t vertexCursor = 0U;
    std::uint32_t indexCursor = 0U;
    std::uint32_t currentBatchVertexCount = 0U;
    auto* mappedSixteenBitIndices = useSixteenBitIndices ? static_cast<std::uint16_t*>(mappedIndicesRaw) : nullptr;
    auto* mappedThirtyTwoBitIndices = useSixteenBitIndices ? nullptr : static_cast<std::uint32_t*>(mappedIndicesRaw);

    for (const auto& mesh : visibleMeshes) {
        const auto meshVertexCount = static_cast<std::uint32_t>(mesh->chartPositionsMeters.size());
        const auto meshIndexCount = static_cast<std::uint32_t>(mesh->triangleIndices.size());
        packRockFormationTileGpuVertices(*mesh, mappedVertices + static_cast<std::size_t>(vertexCursor) *
                                                                     wordsPerRockFormationGpuVertex);
        const glm::vec4 packedStructure = packRockFormationTileGeologicalStructure(*mesh);
        const bool canMergeWithPrevious =
            !drawBatchesOut.empty() &&
            std::memcmp(&drawBatchesOut.back().geologicalStructure, &packedStructure, sizeof(glm::vec4)) == 0 &&
            drawBatchesOut.back().firstIndex + drawBatchesOut.back().indexCount == indexCursor &&
            (!useSixteenBitIndices || (currentBatchVertexCount + meshVertexCount <= 65'535U));
        if (canMergeWithPrevious) {
            const std::uint32_t batchRelativeVertexBase = useSixteenBitIndices ? currentBatchVertexCount : vertexCursor;
            if (useSixteenBitIndices) {
                for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                    mappedSixteenBitIndices[indexCursor + offset] =
                        static_cast<std::uint16_t>(batchRelativeVertexBase + mesh->triangleIndices[offset]);
                }
            } else {
                for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                    mappedThirtyTwoBitIndices[indexCursor + offset] =
                        batchRelativeVertexBase + mesh->triangleIndices[offset];
                }
            }
            drawBatchesOut.back().indexCount += meshIndexCount;
            currentBatchVertexCount += meshVertexCount;
        } else {
            const std::uint32_t batchBaseVertexOffset = useSixteenBitIndices ? vertexCursor : 0U;
            if (useSixteenBitIndices) {
                for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                    mappedSixteenBitIndices[indexCursor + offset] =
                        static_cast<std::uint16_t>(mesh->triangleIndices[offset]);
                }
            } else {
                for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                    mappedThirtyTwoBitIndices[indexCursor + offset] = vertexCursor + mesh->triangleIndices[offset];
                }
            }
            drawBatchesOut.push_back(RockFormationTileDrawBatch{
                .geologicalStructure = packedStructure,
                .baseVertexOffset = batchBaseVertexOffset,
                .firstIndex = indexCursor,
                .indexCount = meshIndexCount,
            });
            currentBatchVertexCount = meshVertexCount;
        }
        vertexCursor += meshVertexCount;
        indexCursor += meshIndexCount;
    }
    return indexCursor / 3U;
}

} // namespace derivean::render::world
