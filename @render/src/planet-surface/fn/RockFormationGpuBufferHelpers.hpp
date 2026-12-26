#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "planet-surface/fn/PackRockFormationGpuVertices.hpp"
#include "planet-surface/fn/SelectVisibleRockFormationTiles.hpp"
#include "planet-surface/schema/RockFormationTileDrawBatch.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::world {

// Per-resident-tile bounding box and indexed GPU draw slice enabling zero-upload draw-time frustum culling.
struct RockFormationUploadedTileBatch {
    glm::dvec3 boxCenterMeters{};
    glm::dvec3 boxHalfExtentsMeters{};
    glm::vec4 geologicalStructure{};
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

// Acquires the reversed-Z opaque 3D rock-formation pipeline reusing PlanetSurface.frag directly (zero fragment cheat).
[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireRockFormationGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/RockFormation.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/PlanetSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 12U,
        .uniformBufferCount = 3U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-rock-formations", requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline bool ensureRockFormationGpuBufferPairCapacity(
    SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usageFlags, std::uint32_t requiredBytes,
    SDL_GPUBuffer*& deviceBuffer, SDL_GPUTransferBuffer*& transferBuffer, std::uint32_t& capacityBytes) {
    if (capacityBytes >= requiredBytes && deviceBuffer != nullptr && transferBuffer != nullptr) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 16'384U));
    const SDL_GPUBufferCreateInfo bufferInformation{usageFlags, nextCapacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextCapacity, 0U};
    auto* createdBuffer = SDL_CreateGPUBuffer(device, &bufferInformation);
    if (createdBuffer == nullptr) {
        return false;
    }
    auto* createdTransfer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (createdTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(device, createdBuffer);
        return false;
    }
    if (transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    }
    if (deviceBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, deviceBuffer);
    }
    deviceBuffer = createdBuffer;
    transferBuffer = createdTransfer;
    capacityBytes = nextCapacity;
    return true;
}

[[nodiscard]] inline bool recordRockFormationGpuBufferUpload(
    SDL_GPUCommandBuffer* commands, SDL_GPUTransferBuffer* vertexTransferBuffer, SDL_GPUBuffer* vertexStorageBuffer,
    std::uint32_t vertexByteCount, SDL_GPUTransferBuffer* indexTransferBuffer, SDL_GPUBuffer* indexBuffer,
    std::uint32_t indexByteCount) noexcept {
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{vertexTransferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{vertexStorageBuffer, 0U, vertexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, true);
    const SDL_GPUTransferBufferLocation indexSource{indexTransferBuffer, 0U};
    const SDL_GPUBufferRegion indexDestination{indexBuffer, 0U, indexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, true);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

// Packs all resident in-range rock-formation tiles into mapped GPU vertex and index transfer buffers, recording one
// frustum-cullable slice per tile while sharing uint16 baseVertexOffset across consecutive same-structure tiles so
// adjacent visible tiles coalesce back into minimal indexed draws at draw time.
[[nodiscard]] inline std::uint32_t stageRockFormationResidentTilesToMappedBuffers(
    std::span<const std::shared_ptr<const engine::surfaceRockFormations::RockFormationTileMesh>> residentMeshes,
    double radiusMeters, glm::vec4* mappedVertices, void* mappedIndicesRaw, bool useSixteenBitIndices,
    std::vector<RockFormationUploadedTileBatch>& uploadedTileBatchesOut) {
    uploadedTileBatchesOut.clear();
    uploadedTileBatchesOut.reserve(residentMeshes.size());
    std::uint32_t vertexCursor = 0U;
    std::uint32_t indexCursor = 0U;
    std::uint32_t groupBaseVertexOffset = 0U;
    std::uint32_t groupVertexCount = 0U;
    glm::vec4 groupGeologicalStructure{};
    bool hasActiveSixteenBitGroup = false;
    auto* mappedSixteenBitIndices = useSixteenBitIndices ? static_cast<std::uint16_t*>(mappedIndicesRaw) : nullptr;
    auto* mappedThirtyTwoBitIndices = useSixteenBitIndices ? nullptr : static_cast<std::uint32_t*>(mappedIndicesRaw);

    for (const auto& mesh : residentMeshes) {
        const auto meshVertexCount = static_cast<std::uint32_t>(mesh->chartPositionsMeters.size());
        const auto meshIndexCount = static_cast<std::uint32_t>(mesh->triangleIndices.size());
        packRockFormationTileGpuVertices(*mesh, mappedVertices + static_cast<std::size_t>(vertexCursor) *
                                                                     wordsPerRockFormationGpuVertex);
        const glm::vec4 packedStructure = packRockFormationTileGeologicalStructure(*mesh);
        std::uint32_t tileBaseVertexOffset = 0U;
        if (useSixteenBitIndices) {
            const bool canShareGroup =
                hasActiveSixteenBitGroup &&
                std::memcmp(&groupGeologicalStructure, &packedStructure, sizeof(glm::vec4)) == 0 &&
                (groupVertexCount + meshVertexCount <= 65'535U);
            if (!canShareGroup) {
                groupBaseVertexOffset = vertexCursor;
                groupVertexCount = 0U;
                groupGeologicalStructure = packedStructure;
                hasActiveSixteenBitGroup = true;
            }
            tileBaseVertexOffset = groupBaseVertexOffset;
            for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                mappedSixteenBitIndices[indexCursor + offset] =
                    static_cast<std::uint16_t>(groupVertexCount + mesh->triangleIndices[offset]);
            }
            groupVertexCount += meshVertexCount;
        } else {
            for (std::uint32_t offset = 0U; offset < meshIndexCount; ++offset) {
                mappedThirtyTwoBitIndices[indexCursor + offset] = vertexCursor + mesh->triangleIndices[offset];
            }
        }

        glm::dvec3 boxCenterMeters{};
        glm::dvec3 boxHalfExtentsMeters{};
        computeRockFormationResidentTileBounds(radiusMeters, *mesh, boxCenterMeters, boxHalfExtentsMeters);
        uploadedTileBatchesOut.push_back(RockFormationUploadedTileBatch{
            .boxCenterMeters = boxCenterMeters,
            .boxHalfExtentsMeters = boxHalfExtentsMeters,
            .geologicalStructure = packedStructure,
            .baseVertexOffset = tileBaseVertexOffset,
            .firstIndex = indexCursor,
            .indexCount = meshIndexCount,
        });
        vertexCursor += meshVertexCount;
        indexCursor += meshIndexCount;
    }
    return indexCursor / 3U;
}

// Frustum-culls uploaded resident tiles for the active camera view, orders visible slices into front-to-back 16 m
// Early-Z rings at draw time without re-uploading GPU buffers, and coalesces contiguous same-structure slices.
inline void collectVisibleRockFormationDrawBatches(std::span<const RockFormationUploadedTileBatch> uploadedTileBatches,
                                                   const RockFormationFrustumPlanes& frustum,
                                                   const glm::dvec3& eyeMeters,
                                                   std::vector<RockFormationTileDrawBatch>& activeDrawBatchesOut,
                                                   std::size_t& visibleTileCountOut) {
    struct VisibleTileOrderEntry {
        std::uint32_t distanceRingBucket = 0U;
        std::size_t uploadedIndex = 0U;
    };

    std::vector<VisibleTileOrderEntry> visibleOrder;
    visibleOrder.reserve(uploadedTileBatches.size());
    for (std::size_t index = 0U; index < uploadedTileBatches.size(); ++index) {
        const RockFormationUploadedTileBatch& tileBatch = uploadedTileBatches[index];
        if (!isRockFormationBoxInFrustum(frustum, eyeMeters, tileBatch.boxCenterMeters,
                                         tileBatch.boxHalfExtentsMeters)) {
            continue;
        }
        const double distanceMeters = glm::length(tileBatch.boxCenterMeters - eyeMeters);
        const auto ringBucket =
            static_cast<std::uint32_t>(std::floor(distanceMeters / rockFormationEarlyZRingBucketMeters));
        visibleOrder.push_back(VisibleTileOrderEntry{ringBucket, index});
    }
    std::ranges::sort(visibleOrder,
                      [](const VisibleTileOrderEntry& first, const VisibleTileOrderEntry& second) noexcept {
                          return first.distanceRingBucket != second.distanceRingBucket
                                     ? (first.distanceRingBucket < second.distanceRingBucket)
                                     : (first.uploadedIndex < second.uploadedIndex);
                      });

    activeDrawBatchesOut.clear();
    visibleTileCountOut = visibleOrder.size();
    for (const VisibleTileOrderEntry& entry : visibleOrder) {
        const RockFormationUploadedTileBatch& tileBatch = uploadedTileBatches[entry.uploadedIndex];
        const bool canMergeWithPrevious =
            !activeDrawBatchesOut.empty() &&
            activeDrawBatchesOut.back().baseVertexOffset == tileBatch.baseVertexOffset &&
            activeDrawBatchesOut.back().firstIndex + activeDrawBatchesOut.back().indexCount == tileBatch.firstIndex &&
            std::memcmp(&activeDrawBatchesOut.back().geologicalStructure, &tileBatch.geologicalStructure,
                        sizeof(glm::vec4)) == 0;
        if (canMergeWithPrevious) {
            activeDrawBatchesOut.back().indexCount += tileBatch.indexCount;
        } else {
            activeDrawBatchesOut.push_back(RockFormationTileDrawBatch{
                .geologicalStructure = tileBatch.geologicalStructure,
                .baseVertexOffset = tileBatch.baseVertexOffset,
                .firstIndex = tileBatch.firstIndex,
                .indexCount = tileBatch.indexCount,
            });
        }
    }
}

} // namespace derivean::render::world
