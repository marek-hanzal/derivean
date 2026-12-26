#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaOperations.hpp"

#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaTransfer.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {
namespace {

using detail::PackedVolumetricBrickPayload;
using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey;
using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash;
using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh;

[[nodiscard]] bool rebuildCompactedVolumetricArenaSnapshot(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const VolumetricTerrainBrickMesh>> activeMeshes,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache, double planetRadiusMeters,
    std::uint64_t currentFrameNumber) {
    std::vector<PackedVolumetricBrickPayload> snapshotPayloads;
    snapshotPayloads.reserve(activeMeshes.size() + arenaState.residentBricks.size());
    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> includedKeys;
    includedKeys.reserve(activeMeshes.size() + arenaState.residentBricks.size());

    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    const auto tryAppendSnapshotMesh = [&](const VolumetricTerrainBrickMesh& mesh, std::uint64_t lastUsedFrame) {
        if (snapshotPayloads.size() >= volumetricGpuBrickMaximumResidentCount ||
            !includedKeys.insert(mesh.key).second) {
            return;
        }
        PackedVolumetricBrickPayload payload{};
        if (!detail::buildPackedVolumetricBrickPayload(mesh, planetRadiusMeters, lastUsedFrame, payload)) {
            return;
        }
        const auto nextVertices = totalVertices + static_cast<std::uint32_t>(payload.vertices.size());
        const auto nextIndices = totalPaddedIndices + static_cast<std::uint32_t>(payload.paddedIndices.size());
        if (nextVertices > volumetricMaximumVertexArenaCount || nextIndices > volumetricMaximumIndexArenaCount) {
            return;
        }
        totalVertices = nextVertices;
        totalPaddedIndices = nextIndices;
        snapshotPayloads.push_back(std::move(payload));
    };

    for (const auto& activeMesh : activeMeshes) {
        if (activeMesh && activeMesh->valid && !activeMesh->empty) {
            tryAppendSnapshotMesh(*activeMesh, currentFrameNumber);
        }
    }
    for (const auto& [brickKey, slot] : arenaState.residentBricks) {
        if (currentFrameNumber >= slot.lastUsedFrame + volumetricGpuBrickStaleGraceFrames) {
            continue;
        }
        if (const auto residentMesh = brickCache.findResidentBrick(brickKey);
            residentMesh && residentMesh->valid && !residentMesh->empty) {
            tryAppendSnapshotMesh(*residentMesh, slot.lastUsedFrame);
        }
    }

    arenaState.residentBricks.clear();
    arenaState.pendingAppendedKeys.clear();
    arenaState.vertexHighWaterCount = 0U;
    arenaState.indexHighWaterCount = 0U;
    if (snapshotPayloads.empty()) {
        arenaState.requiresFullRebuild = false;
        return true;
    }
    if (!detail::ensureVolumetricGpuStorageAndIndexBuffers(device, arenaState, totalVertices, totalPaddedIndices)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousVolumetricBrickPayloads(device, commandBuffer, arenaState, snapshotPayloads, 0U, 0U,
                                                         true, uploadedBytes)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    detail::recordUploadedVolumetricBrickSlots(arenaState, snapshotPayloads, arenaState.vertexHighWaterCount,
                                               arenaState.indexHighWaterCount, false);
    arenaState.hasPendingFullRebuild = true;
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.requiresFullRebuild = false;
    arenaState.lastUploadedBytes = uploadedBytes;
    return true;
}

} // namespace

void releaseVolumetricTerrainGpuArena(SDL_GPUDevice* device, VolumetricTerrainGpuArenaState& arenaState) noexcept {
    if (device != nullptr) {
        if (arenaState.transferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, arenaState.transferBuffer);
        }
        if (arenaState.indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, arenaState.indexBuffer);
        }
        if (arenaState.vertexStorageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, arenaState.vertexStorageBuffer);
        }
    }
    arenaState = {};
}

void invalidateVolumetricTerrainGpuArenaResidentSlots(VolumetricTerrainGpuArenaState& arenaState) noexcept {
    arenaState.residentBricks.clear();
    arenaState.pendingAppendedKeys.clear();
    arenaState.vertexHighWaterCount = 0U;
    arenaState.indexHighWaterCount = 0U;
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.hasPendingFullRebuild = false;
    arenaState.requiresFullRebuild = true;
    arenaState.lastUploadedBytes = 0U;
}

bool uploadVolumetricTerrainBricksToArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const VolumetricTerrainBrickMesh>> activeMeshes,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache, double planetRadiusMeters,
    std::uint64_t currentFrameNumber) {
    arenaState.lastUploadedBytes = 0U;
    if (device == nullptr || commandBuffer == nullptr || activeMeshes.empty()) {
        return true;
    }

    const bool mustRebuildSnapshot = arenaState.vertexStorageBuffer == nullptr || arenaState.indexBuffer == nullptr ||
                                     arenaState.requiresFullRebuild || arenaState.hasPendingIncrementalUpload ||
                                     arenaState.hasPendingFullRebuild;
    if (mustRebuildSnapshot) {
        return rebuildCompactedVolumetricArenaSnapshot(device, commandBuffer, arenaState, activeMeshes, brickCache,
                                                       planetRadiusMeters, currentFrameNumber);
    }

    std::vector<PackedVolumetricBrickPayload> newPayloads;
    std::uint32_t additionalVertices = 0U;
    std::uint32_t additionalIndices = 0U;
    for (const auto& mesh : activeMeshes) {
        if (!mesh || !mesh->valid || mesh->empty) {
            continue;
        }
        if (const auto iterator = arenaState.residentBricks.find(mesh->key);
            iterator != arenaState.residentBricks.end()) {
            iterator->second.lastUsedFrame = currentFrameNumber;
            continue;
        }
        PackedVolumetricBrickPayload payload{};
        if (detail::buildPackedVolumetricBrickPayload(*mesh, planetRadiusMeters, currentFrameNumber, payload)) {
            additionalVertices += static_cast<std::uint32_t>(payload.vertices.size());
            additionalIndices += static_cast<std::uint32_t>(payload.paddedIndices.size());
            newPayloads.push_back(std::move(payload));
        }
    }
    if (newPayloads.empty()) {
        return true;
    }

    const bool exceedsCapacity =
        static_cast<std::uint64_t>(arenaState.vertexHighWaterCount) + additionalVertices >
            arenaState.vertexCapacityCount ||
        static_cast<std::uint64_t>(arenaState.indexHighWaterCount) + additionalIndices >
            arenaState.indexCapacityCount ||
        arenaState.residentBricks.size() + newPayloads.size() > volumetricGpuBrickMaximumResidentCount;
    if (exceedsCapacity) {
        return rebuildCompactedVolumetricArenaSnapshot(device, commandBuffer, arenaState, activeMeshes, brickCache,
                                                       planetRadiusMeters, currentFrameNumber);
    }

    arenaState.previousVertexHighWaterCount = arenaState.vertexHighWaterCount;
    arenaState.previousIndexHighWaterCount = arenaState.indexHighWaterCount;
    arenaState.pendingAppendedKeys.clear();
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousVolumetricBrickPayloads(device, commandBuffer, arenaState, newPayloads,
                                                         arenaState.vertexHighWaterCount,
                                                         arenaState.indexHighWaterCount, false, uploadedBytes)) {
        return false;
    }
    detail::recordUploadedVolumetricBrickSlots(arenaState, newPayloads, arenaState.vertexHighWaterCount,
                                               arenaState.indexHighWaterCount, true);
    arenaState.hasPendingIncrementalUpload = true;
    arenaState.lastUploadedBytes = uploadedBytes;
    return true;
}

void finishVolumetricTerrainGpuArenaSubmission(VolumetricTerrainGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        if (arenaState.hasPendingFullRebuild) {
            invalidateVolumetricTerrainGpuArenaResidentSlots(arenaState);
            return;
        }
        if (arenaState.hasPendingIncrementalUpload) {
            for (const VolumetricTerrainBrickKey& brickKey : arenaState.pendingAppendedKeys) {
                arenaState.residentBricks.erase(brickKey);
            }
            arenaState.vertexHighWaterCount = arenaState.previousVertexHighWaterCount;
            arenaState.indexHighWaterCount = arenaState.previousIndexHighWaterCount;
        }
    }
    arenaState.pendingAppendedKeys.clear();
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.hasPendingFullRebuild = false;
}

} // namespace derivean::render::world
