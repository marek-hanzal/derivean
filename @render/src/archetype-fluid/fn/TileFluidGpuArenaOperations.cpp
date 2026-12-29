#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::archetypeFluid {
namespace {

struct BudgetedTileUploadSelection {
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>> selectedTiles;
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    bool deferredAnyTile = false;
};

[[nodiscard]] BudgetedTileUploadSelection selectBudgetedTiles(
    TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    bool skipAlreadyResident, std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds,
    std::chrono::steady_clock::time_point uploadStarted) {
    BudgetedTileUploadSelection selection{};
    std::size_t accumulatedBytes = 0U;
    for (const auto& tile : activeTiles) {
        if (!tile || !tile->hasFluid || tile->vertices.empty() || tile->paddedIndices.empty()) {
            continue;
        }
        if (skipAlreadyResident) {
            if (const auto iterator = arenaState.residentSlots.find(tile->key);
                iterator != arenaState.residentSlots.end()) {
                iterator->second.lastUsedFrame = currentFrameNumber;
                continue;
            }
        }
        if (uploadBudgetMilliseconds >= 0.0 && uploadBudgetMilliseconds <= 0.0) {
            selection.deferredAnyTile = true;
            continue;
        }
        const std::size_t tileBytes =
            tile->vertices.size() * sizeof(ArchetypeFluidGpuVertex) + tile->paddedIndices.size() * sizeof(std::uint16_t);
        const bool byteBudgetExceeded =
            maximumUploadBytesPerFrame > 0U && !selection.selectedTiles.empty() &&
            accumulatedBytes + tileBytes > maximumUploadBytesPerFrame;
        const bool timeBudgetExceeded =
            uploadBudgetMilliseconds > 0.0 && !selection.selectedTiles.empty() &&
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count() >=
                uploadBudgetMilliseconds;
        if (byteBudgetExceeded || timeBudgetExceeded ||
            selection.selectedTiles.size() >= archetypeFluidMaximumResidentGpuSlots) {
            selection.deferredAnyTile = true;
            continue;
        }
        selection.selectedTiles.push_back(tile);
        selection.totalVertices += static_cast<std::uint32_t>(tile->vertices.size());
        selection.totalPaddedIndices += static_cast<std::uint32_t>(tile->paddedIndices.size());
        accumulatedBytes += tileBytes;
    }
    return selection;
}

[[nodiscard]] bool rebuildCompactedArenaSnapshot(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds, bool* hasDeferredUploadOut,
    double* recordedUploadMillisecondsOut) {
    const auto uploadStarted = std::chrono::steady_clock::now();
    if (uploadBudgetMilliseconds >= 0.0 && uploadBudgetMilliseconds <= 0.0) {
        if (hasDeferredUploadOut != nullptr) {
            *hasDeferredUploadOut = true;
        }
        return true;
    }

    const BudgetedTileUploadSelection selection = selectBudgetedTiles(
        arenaState, activeTiles, currentFrameNumber, false, maximumUploadBytesPerFrame, uploadBudgetMilliseconds,
        uploadStarted);
    arenaState.residentSlots.clear();
    arenaState.pendingAppendedKeys.clear();
    arenaState.vertexHighWaterCount = arenaState.indexHighWaterCount = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = selection.deferredAnyTile;
    }
    if (selection.selectedTiles.empty()) {
        arenaState.requiresFullRebuild = false;
        return true;
    }
    if (!detail::ensureFluidArenaBuffers(device, arenaState, selection.totalVertices, selection.totalPaddedIndices)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousFluidTilePayloads(device, commandBuffer, arenaState, selection.selectedTiles, 0U, 0U,
                                                   true, uploadedBytes)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    detail::recordUploadedFluidTileSlots(arenaState, selection.selectedTiles, currentFrameNumber,
                                         arenaState.vertexHighWaterCount, arenaState.indexHighWaterCount, false);
    arenaState.hasPendingFullRebuild = true;
    arenaState.hasPendingIncrementalUpload = arenaState.requiresFullRebuild = false;
    arenaState.lastUploadedBytes = uploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

} // namespace

void releaseTileFluidGpuArena(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState) noexcept {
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

void invalidateTileFluidGpuArena(TileFluidGpuArenaState& arenaState) noexcept {
    arenaState.residentSlots.clear();
    arenaState.pendingAppendedKeys.clear();
    arenaState.vertexHighWaterCount = arenaState.indexHighWaterCount = 0U;
    arenaState.hasPendingIncrementalUpload = arenaState.hasPendingFullRebuild = false;
    arenaState.requiresFullRebuild = true;
    arenaState.lastUploadedBytes = 0U;
}

bool uploadArchetypeFluidTilesToArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds, bool* hasDeferredUploadOut,
    double* recordedUploadMillisecondsOut) {
    arenaState.lastUploadedBytes = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = false;
    }
    if (device == nullptr || commandBuffer == nullptr || activeTiles.empty()) {
        return true;
    }

    const bool mustRebuildSnapshot = arenaState.vertexStorageBuffer == nullptr || arenaState.indexBuffer == nullptr ||
                                     arenaState.requiresFullRebuild || arenaState.hasPendingIncrementalUpload ||
                                     arenaState.hasPendingFullRebuild;
    if (mustRebuildSnapshot) {
        return rebuildCompactedArenaSnapshot(device, commandBuffer, arenaState, activeTiles, currentFrameNumber,
                                             maximumUploadBytesPerFrame, uploadBudgetMilliseconds, hasDeferredUploadOut,
                                             recordedUploadMillisecondsOut);
    }

    const auto uploadStarted = std::chrono::steady_clock::now();
    const BudgetedTileUploadSelection selection = selectBudgetedTiles(
        arenaState, activeTiles, currentFrameNumber, true, maximumUploadBytesPerFrame, uploadBudgetMilliseconds,
        uploadStarted);
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = selection.deferredAnyTile;
    }
    if (selection.selectedTiles.empty()) {
        return true;
    }

    const bool exceedsCapacity =
        static_cast<std::uint64_t>(arenaState.vertexHighWaterCount) + selection.totalVertices >
            arenaState.vertexCapacityCount ||
        static_cast<std::uint64_t>(arenaState.indexHighWaterCount) + selection.totalPaddedIndices >
            arenaState.indexCapacityCount ||
        arenaState.residentSlots.size() + selection.selectedTiles.size() > archetypeFluidMaximumResidentGpuSlots;
    if (exceedsCapacity) {
        return rebuildCompactedArenaSnapshot(device, commandBuffer, arenaState, activeTiles, currentFrameNumber,
                                             maximumUploadBytesPerFrame, uploadBudgetMilliseconds, hasDeferredUploadOut,
                                             recordedUploadMillisecondsOut);
    }

    arenaState.previousVertexHighWaterCount = arenaState.vertexHighWaterCount;
    arenaState.previousIndexHighWaterCount = arenaState.indexHighWaterCount;
    arenaState.pendingAppendedKeys.clear();
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousFluidTilePayloads(device, commandBuffer, arenaState, selection.selectedTiles,
                                                   arenaState.vertexHighWaterCount, arenaState.indexHighWaterCount,
                                                   false, uploadedBytes)) {
        return false;
    }
    detail::recordUploadedFluidTileSlots(arenaState, selection.selectedTiles, currentFrameNumber,
                                         arenaState.vertexHighWaterCount, arenaState.indexHighWaterCount, true);
    arenaState.hasPendingIncrementalUpload = true;
    arenaState.lastUploadedBytes = uploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

void collectDrawableTileFluidBatches(
    const TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles,
    std::vector<TileFluidDrawBatch>& drawBatchesOut) {
    drawBatchesOut.clear();
    if (arenaState.vertexStorageBuffer == nullptr || arenaState.indexBuffer == nullptr || activeTiles.empty()) {
        return;
    }
    drawBatchesOut.reserve(activeTiles.size());
    for (const auto& tile : activeTiles) {
        if (!tile || !tile->hasFluid) {
            continue;
        }
        if (const auto iterator = arenaState.residentSlots.find(tile->key); iterator != arenaState.residentSlots.end()) {
            const TileFluidGpuSlot& slot = iterator->second;
            if (slot.indexCount >= 3U) {
                drawBatchesOut.push_back(TileFluidDrawBatch{
                    .firstVertex = slot.firstVertex,
                    .firstIndex = slot.firstIndex,
                    .indexCount = slot.indexCount,
                });
            }
        }
    }
}

void finishTileFluidGpuArenaSubmission(TileFluidGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        if (arenaState.hasPendingFullRebuild) {
            invalidateTileFluidGpuArena(arenaState);
            return;
        }
        if (arenaState.hasPendingIncrementalUpload) {
            for (const ArchetypeFluidTileKey& appendedKey : arenaState.pendingAppendedKeys) {
                arenaState.residentSlots.erase(appendedKey);
            }
            arenaState.vertexHighWaterCount = arenaState.previousVertexHighWaterCount;
            arenaState.indexHighWaterCount = arenaState.previousIndexHighWaterCount;
        }
    }
    arenaState.pendingAppendedKeys.clear();
    arenaState.hasPendingIncrementalUpload = false;
    arenaState.hasPendingFullRebuild = false;
}

} // namespace derivean::render::archetypeFluid
