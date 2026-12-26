#pragma once

#include "planet-surface/schema/RockFormationTileDrawBatch.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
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

// Orders resident tiles in canonical planet-fixed coordinates so walking or camera rotation within the same resident
// set preserves identical staged buffer order and triggers zero GPU re-uploads; front-to-back Early-Z sorting happens
// strictly at draw time inside collectVisibleRockFormationDrawBatches.
inline void sortResidentRockFormationMeshesCanonical(
    std::vector<std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>>& residentMeshes) noexcept {
    std::ranges::sort(residentMeshes, [](const auto& first, const auto& second) noexcept {
        if (first->tileOriginChartMeters.y != second->tileOriginChartMeters.y) {
            return first->tileOriginChartMeters.y < second->tileOriginChartMeters.y;
        }
        if (first->tileOriginChartMeters.x != second->tileOriginChartMeters.x) {
            return first->tileOriginChartMeters.x < second->tileOriginChartMeters.x;
        }
        return first->chartPositionsMeters.size() > second->chartPositionsMeters.size();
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

[[nodiscard]] inline std::uint8_t resolveRockFormationDominantLithologyFamily(
    const engine::surfaceRockFormations::RockFormationTileMesh& mesh) noexcept {
    using namespace engine::surfaceExplorer;
    if (mesh.evaporitePolygonsWeight >= 0.35f && mesh.evaporitePolygonsWeight >= mesh.sedimentaryBeddingWeight &&
        mesh.evaporitePolygonsWeight >= mesh.columnarBasaltWeight) {
        return surfaceLithologyFamilyEvaporite;
    }
    if (mesh.sedimentaryBeddingWeight >= 0.35f && mesh.sedimentaryBeddingWeight >= mesh.columnarBasaltWeight) {
        if (!mesh.matteAlbedoRgb.empty()) {
            const glm::vec3 representativeAlbedo = mesh.matteAlbedoRgb[mesh.matteAlbedoRgb.size() / 2U];
            if (representativeAlbedo.r >= 0.36f && representativeAlbedo.g >= 0.36f &&
                representativeAlbedo.b >= 0.80f * representativeAlbedo.r) {
                return surfaceLithologyFamilyLimestoneCarbonate;
            }
        }
        return surfaceLithologyFamilySandstoneSedimentary;
    }
    if (mesh.columnarBasaltWeight >= 0.35f && mesh.columnarBasaltWeight >= mesh.metamorphicFoliationWeight) {
        return surfaceLithologyFamilyBasaltMafic;
    }
    return surfaceLithologyFamilyGraniteFelsic;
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
        .dominantLithologyFamily = resolveRockFormationDominantLithologyFamily(mesh),
        .layeredSurfaceEnabled = true,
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

} // namespace derivean::render::world
