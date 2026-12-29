#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::archetypeFluid {
namespace {

struct BudgetedTileUploadSelection {
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>> selectedTiles;
    std::uint32_t totalVertices = 0U;
    bool deferredAnyTile = false;
};

[[nodiscard]] BudgetedTileUploadSelection selectBudgetedTiles(
    TileFluidGpuArenaState& arenaState, std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles,
    std::uint64_t currentFrameNumber, bool skipAlreadyResident, bool enforceIncrementalBudget,
    std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds,
    std::chrono::steady_clock::time_point uploadStarted) {
    BudgetedTileUploadSelection selection{};
    selection.selectedTiles.reserve(std::min(activeTiles.size(), archetypeFluidMaximumResidentGpuSlots));
    std::size_t accumulatedBytes = 0U;
    for (const auto& tile : activeTiles) {
        if (!tile || !tile->hasFluid || tile->vertices.empty()) {
            continue;
        }
        if (skipAlreadyResident) {
            const ArchetypeFluidBoundsKey boundsKey{tile->key.westMeters, tile->key.northMeters, tile->key.edgeMeters};
            if (const auto iterator = arenaState.residentSlots.find(boundsKey);
                iterator != arenaState.residentSlots.end()) {
                iterator->second.lastUsedFrame = currentFrameNumber;
                if (iterator->second.sourceMatterRevision == tile->key.sourceMatterRevision &&
                    iterator->second.liveOverlayRevision == tile->key.liveOverlayRevision) {
                    continue;
                }
            }
        }
        if (enforceIncrementalBudget && uploadBudgetMilliseconds == 0.0) {
            selection.deferredAnyTile = true;
            continue;
        }
        const auto tileVertexCount = static_cast<std::uint32_t>(tile->vertices.size());
        const bool hardCapacityExceeded = selection.selectedTiles.size() >= archetypeFluidMaximumResidentGpuSlots ||
                                          static_cast<std::uint64_t>(selection.totalVertices) + tileVertexCount >
                                              archetypeFluidMaximumVertexArenaCount;
        const std::size_t tileBytes = tile->vertices.size() * sizeof(ArchetypeFluidGpuVertex);
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
        const bool incrementalBudgetExceeded =
            enforceIncrementalBudget && !selection.selectedTiles.empty() &&
            ((maximumUploadBytesPerFrame > 0U && accumulatedBytes + tileBytes > maximumUploadBytesPerFrame) ||
             (uploadBudgetMilliseconds > 0.0 && elapsedMilliseconds >= uploadBudgetMilliseconds));
        if (hardCapacityExceeded || incrementalBudgetExceeded) {
            selection.deferredAnyTile = true;
            continue;
        }
        selection.selectedTiles.push_back(tile);
        selection.totalVertices += tileVertexCount;
        accumulatedBytes += tileBytes;
    }
    return selection;
}

[[nodiscard]] bool rebuildCompactedArenaSnapshot(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    double uploadBudgetMilliseconds, bool* hasDeferredUploadOut, double* recordedUploadMillisecondsOut) {
    const auto uploadStarted = std::chrono::steady_clock::now();
    if (arenaState.vertexStorageBuffer != nullptr && !arenaState.requiresFullRebuild &&
        uploadBudgetMilliseconds == 0.0) {
        if (hasDeferredUploadOut != nullptr) {
            *hasDeferredUploadOut = true;
        }
        return true;
    }

    const BudgetedTileUploadSelection selection =
        selectBudgetedTiles(arenaState, activeTiles, currentFrameNumber, false, false, 0U, -1.0, uploadStarted);
    arenaState.residentSlots.clear();
    arenaState.pendingSlotMutations.clear();
    arenaState.vertexHighWaterCount = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = selection.deferredAnyTile;
    }
    if (selection.selectedTiles.empty()) {
        arenaState.requiresFullRebuild = false;
        return true;
    }
    std::size_t uploadedBytes = 0U;
    if (!detail::ensureFluidArenaVertexBuffer(device, arenaState, selection.totalVertices) ||
        !detail::uploadContiguousFluidTilePayloads(device, commandBuffer, arenaState, selection.selectedTiles, 0U, true,
                                                   uploadedBytes)) {
        arenaState.requiresFullRebuild = true;
        return false;
    }
    detail::recordUploadedFluidTileSlots(arenaState, selection.selectedTiles, currentFrameNumber,
                                         arenaState.vertexHighWaterCount, false);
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
        if (arenaState.vertexStorageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, arenaState.vertexStorageBuffer);
        }
    }
    arenaState = {};
}

void invalidateTileFluidGpuArena(TileFluidGpuArenaState& arenaState) noexcept {
    arenaState.residentSlots.clear();
    arenaState.pendingSlotMutations.clear();
    arenaState.vertexHighWaterCount = 0U;
    arenaState.hasPendingIncrementalUpload = arenaState.hasPendingFullRebuild = false;
    arenaState.requiresFullRebuild = true;
    arenaState.lastUploadedBytes = 0U;
}

bool uploadArchetypeFluidTilesToArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                      TileFluidGpuArenaState& arenaState,
                                      std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles,
                                      std::uint64_t currentFrameNumber, std::size_t maximumUploadBytesPerFrame,
                                      double uploadBudgetMilliseconds, bool* hasDeferredUploadOut,
                                      double* recordedUploadMillisecondsOut) {
    arenaState.lastUploadedBytes = 0U;
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = false;
    }
    if (device == nullptr || commandBuffer == nullptr || activeTiles.empty()) {
        return true;
    }

    const bool mustRebuildSnapshot = arenaState.vertexStorageBuffer == nullptr || arenaState.requiresFullRebuild ||
                                     arenaState.hasPendingIncrementalUpload || arenaState.hasPendingFullRebuild;
    if (mustRebuildSnapshot) {
        return rebuildCompactedArenaSnapshot(device, commandBuffer, arenaState, activeTiles, currentFrameNumber,
                                             uploadBudgetMilliseconds, hasDeferredUploadOut,
                                             recordedUploadMillisecondsOut);
    }

    const auto uploadStarted = std::chrono::steady_clock::now();
    const BudgetedTileUploadSelection selection =
        selectBudgetedTiles(arenaState, activeTiles, currentFrameNumber, true, true, maximumUploadBytesPerFrame,
                            uploadBudgetMilliseconds, uploadStarted);
    if (hasDeferredUploadOut != nullptr) {
        *hasDeferredUploadOut = selection.deferredAnyTile;
    }
    if (selection.selectedTiles.empty()) {
        return true;
    }

    const bool exceedsCapacity =
        static_cast<std::uint64_t>(arenaState.vertexHighWaterCount) + selection.totalVertices >
            arenaState.vertexCapacityCount ||
        arenaState.residentSlots.size() + selection.selectedTiles.size() > archetypeFluidMaximumResidentGpuSlots;
    if (exceedsCapacity) {
        return rebuildCompactedArenaSnapshot(device, commandBuffer, arenaState, activeTiles, currentFrameNumber,
                                             uploadBudgetMilliseconds, hasDeferredUploadOut,
                                             recordedUploadMillisecondsOut);
    }

    arenaState.previousVertexHighWaterCount = arenaState.vertexHighWaterCount;
    arenaState.pendingSlotMutations.clear();
    std::size_t uploadedBytes = 0U;
    if (!detail::uploadContiguousFluidTilePayloads(device, commandBuffer, arenaState, selection.selectedTiles,
                                                   arenaState.vertexHighWaterCount, false, uploadedBytes)) {
        return false;
    }
    detail::recordUploadedFluidTileSlots(arenaState, selection.selectedTiles, currentFrameNumber,
                                         arenaState.vertexHighWaterCount, true);
    arenaState.hasPendingIncrementalUpload = true;
    arenaState.lastUploadedBytes = uploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

bool uploadFluidPassArenas(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                           TileFluidGpuArenaState& opaqueArena,
                           std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeOpaqueTiles,
                           TileFluidGpuArenaState& translucentArena,
                           std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTranslucentTiles,
                           std::uint64_t currentFrameNumber, bool allowProgressiveStreaming,
                           double uploadBudgetMilliseconds, bool& deferredGpuUploadPendingOut,
                           std::size_t& lastUploadedGeometryBytesOut) {
    const double resolvedBudgetMilliseconds =
        allowProgressiveStreaming
            ? (uploadBudgetMilliseconds >= 0.0
                   ? std::min(uploadBudgetMilliseconds, world::maximumProgressiveSurfaceGpuUploadMilliseconds)
                   : world::maximumProgressiveSurfaceGpuUploadMilliseconds)
            : -1.0;
    const std::size_t byteBudget = allowProgressiveStreaming ? archetypeFluidMaximumProgressiveUploadBytesPerFrame : 0U;
    double elapsedUploadMilliseconds = 0.0;
    bool opaqueDeferred = false;
    bool translucentDeferred = false;
    if (!uploadArchetypeFluidTilesToArena(device, commandBuffer, opaqueArena, activeOpaqueTiles, currentFrameNumber,
                                          byteBudget, resolvedBudgetMilliseconds, &opaqueDeferred,
                                          &elapsedUploadMilliseconds) ||
        !uploadArchetypeFluidTilesToArena(
            device, commandBuffer, translucentArena, activeTranslucentTiles, currentFrameNumber,
            byteBudget > 0U
                ? (byteBudget > opaqueArena.lastUploadedBytes ? (byteBudget - opaqueArena.lastUploadedBytes) : 1U)
                : 0U,
            resolvedBudgetMilliseconds >= 0.0 ? std::max(0.0, resolvedBudgetMilliseconds - elapsedUploadMilliseconds)
                                              : -1.0,
            &translucentDeferred, &elapsedUploadMilliseconds)) {
        return false;
    }
    deferredGpuUploadPendingOut = opaqueDeferred || translucentDeferred;
    lastUploadedGeometryBytesOut = opaqueArena.lastUploadedBytes + translucentArena.lastUploadedBytes;
    return true;
}

void finishTileFluidGpuArenaSubmission(TileFluidGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    if (!wasSubmitted && arenaState.hasPendingFullRebuild) {
        invalidateTileFluidGpuArena(arenaState);
        return;
    }
    if (!wasSubmitted && arenaState.hasPendingIncrementalUpload) {
        detail::rollbackPendingFluidSlotMutations(arenaState);
    }
    arenaState.pendingSlotMutations.clear();
    arenaState.hasPendingIncrementalUpload = arenaState.hasPendingFullRebuild = false;
}

} // namespace derivean::render::archetypeFluid
