#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaOperations.hpp"

#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArenaPacking.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaTransfer.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey;
using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh;

[[nodiscard]] bool rebuildCompactedVolumetricArenaSnapshot(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const VolumetricTerrainBrickMesh>> activeMeshes,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache, double planetRadiusMeters,
    std::uint64_t currentFrameNumber, std::size_t maximumUploadBytesPerFrame, double gpuUploadBudgetMilliseconds,
    bool* hasDeferredUploadOut, double* recordedUploadMillisecondsOut) {
    const auto uploadStarted = std::chrono::steady_clock::now();
    if (gpuUploadBudgetMilliseconds >= 0.0 && gpuUploadBudgetMilliseconds <= 0.0) {
        if (hasDeferredUploadOut != nullptr) {
            *hasDeferredUploadOut = true;
        }
        return true;
    }

    const detail::PackedVolumetricUploadBatch batch = detail::collectBudgetedVolumetricSnapshotPayloads(
        arenaState, activeMeshes, brickCache, planetRadiusMeters, currentFrameNumber, maximumUploadBytesPerFrame,
        gpuUploadBudgetMilliseconds, uploadStarted);
    arenaState.residentBricks.clear();
    arenaState.pendingSlotMutations.clear();
    arenaState.vertexHighWaterCount = 0U;
    arenaState.indexHighWaterCount = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = batch.deferredAnyActiveMesh;
    }
    if (batch.payloads.empty()) {
        arenaState.requiresFullRebuild = false;
        return true;
    }
    if (!detail::ensureVolumetricGpuStorageAndIndexBuffers(device, arenaState, batch.totalVertices,
                                                           batch.totalPaddedIndices)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousVolumetricBrickPayloads(device, commandBuffer, arenaState, batch.payloads, 0U, 0U,
                                                         true, uploadedBytes)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    detail::recordUploadedVolumetricBrickSlots(arenaState, batch.payloads, arenaState.vertexHighWaterCount,
                                               arenaState.indexHighWaterCount, false);
    arenaState.hasPendingFullRebuild = true;
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.requiresFullRebuild = false;
    arenaState.lastUploadedBytes = uploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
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
    arenaState.retainedStaleMeshes.clear();
    arenaState.pendingSlotMutations.clear();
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
    std::uint64_t currentFrameNumber, std::size_t maximumUploadBytesPerFrame, double gpuUploadBudgetMilliseconds,
    bool* hasDeferredUploadOut, double* recordedUploadMillisecondsOut) {
    arenaState.lastUploadedBytes = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = false;
    }
    if (device == nullptr || commandBuffer == nullptr || activeMeshes.empty()) {
        return true;
    }

    const bool mustRebuildSnapshot = arenaState.vertexStorageBuffer == nullptr || arenaState.indexBuffer == nullptr ||
                                     arenaState.requiresFullRebuild || arenaState.hasPendingIncrementalUpload ||
                                     arenaState.hasPendingFullRebuild;
    if (mustRebuildSnapshot) {
        return rebuildCompactedVolumetricArenaSnapshot(device, commandBuffer, arenaState, activeMeshes, brickCache,
                                                       planetRadiusMeters, currentFrameNumber,
                                                       maximumUploadBytesPerFrame, gpuUploadBudgetMilliseconds,
                                                       hasDeferredUploadOut, recordedUploadMillisecondsOut);
    }

    const auto uploadStarted = std::chrono::steady_clock::now();
    const detail::PackedVolumetricUploadBatch batch = detail::collectBudgetedVolumetricIncrementalPayloads(
        arenaState, activeMeshes, planetRadiusMeters, currentFrameNumber, maximumUploadBytesPerFrame,
        gpuUploadBudgetMilliseconds, uploadStarted);
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = batch.deferredAnyActiveMesh;
    }
    if (batch.payloads.empty()) {
        return true;
    }

    const bool exceedsCapacity =
        static_cast<std::uint64_t>(arenaState.vertexHighWaterCount) + batch.totalVertices >
            arenaState.vertexCapacityCount ||
        static_cast<std::uint64_t>(arenaState.indexHighWaterCount) + batch.totalPaddedIndices >
            arenaState.indexCapacityCount ||
        arenaState.residentBricks.size() + batch.payloads.size() > volumetricGpuBrickMaximumResidentCount;
    if (exceedsCapacity) {
        return rebuildCompactedVolumetricArenaSnapshot(device, commandBuffer, arenaState, activeMeshes, brickCache,
                                                       planetRadiusMeters, currentFrameNumber,
                                                       maximumUploadBytesPerFrame, gpuUploadBudgetMilliseconds,
                                                       hasDeferredUploadOut, recordedUploadMillisecondsOut);
    }

    arenaState.previousVertexHighWaterCount = arenaState.vertexHighWaterCount;
    arenaState.previousIndexHighWaterCount = arenaState.indexHighWaterCount;
    arenaState.pendingSlotMutations.clear();
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousVolumetricBrickPayloads(device, commandBuffer, arenaState, batch.payloads,
                                                         arenaState.vertexHighWaterCount,
                                                         arenaState.indexHighWaterCount, false, uploadedBytes)) {
        return false;
    }
    detail::recordUploadedVolumetricBrickSlots(arenaState, batch.payloads, arenaState.vertexHighWaterCount,
                                               arenaState.indexHighWaterCount, true);
    arenaState.hasPendingIncrementalUpload = true;
    arenaState.lastUploadedBytes = uploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

void finishVolumetricTerrainGpuArenaSubmission(VolumetricTerrainGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        if (arenaState.hasPendingFullRebuild) {
            invalidateVolumetricTerrainGpuArenaResidentSlots(arenaState);
            return;
        }
        if (arenaState.hasPendingIncrementalUpload) {
            for (auto iterator = arenaState.pendingSlotMutations.rbegin();
                 iterator != arenaState.pendingSlotMutations.rend(); ++iterator) {
                if (iterator->previousSlot.has_value()) {
                    arenaState.residentBricks.insert_or_assign(iterator->key, *iterator->previousSlot);
                } else {
                    arenaState.residentBricks.erase(iterator->key);
                }
            }
            arenaState.vertexHighWaterCount = arenaState.previousVertexHighWaterCount;
            arenaState.indexHighWaterCount = arenaState.previousIndexHighWaterCount;
        }
    } else if (!arenaState.retainedStaleMeshes.empty()) {
        std::erase_if(arenaState.retainedStaleMeshes, [&](const auto& entry) noexcept {
            const auto slotIterator = arenaState.residentBricks.find(entry.first);
            return slotIterator == arenaState.residentBricks.end() || !slotIterator->second.staleContent;
        });
    }
    arenaState.pendingSlotMutations.clear();
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.hasPendingFullRebuild = false;
}

} // namespace derivean::render::world
