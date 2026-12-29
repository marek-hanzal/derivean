#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"

#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileFluidGpuArena.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuCompaction.hpp"
#include "terrain-tile-manager/fn/TerrainTileSolidGpuArenas.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager {
namespace {

void clearPendingFlagsOnAllArenas(TerrainTileGpuArenaState& arenaState) noexcept {
    arenaState.volumetricArena.hasPendingIncrementalUpload = arenaState.volumetricArena.hasPendingFullRebuild = false;
    arenaState.meshletArena.hasPendingIncrementalUpload = arenaState.meshletArena.hasPendingFullRebuild = false;
    arenaState.opaqueFluidArena.hasPendingIncrementalUpload = arenaState.opaqueFluidArena.hasPendingFullRebuild = false;
    arenaState.translucentFluidArena.hasPendingIncrementalUpload =
        arenaState.translucentFluidArena.hasPendingFullRebuild = false;
}

[[nodiscard]] bool hasAnyPendingSubmission(const TerrainTileGpuArenaState& arenaState) noexcept {
    return arenaState.volumetricArena.hasPendingIncrementalUpload || arenaState.volumetricArena.hasPendingFullRebuild ||
           arenaState.meshletArena.hasPendingIncrementalUpload || arenaState.meshletArena.hasPendingFullRebuild ||
           arenaState.opaqueFluidArena.hasPendingIncrementalUpload ||
           arenaState.opaqueFluidArena.hasPendingFullRebuild ||
           arenaState.translucentFluidArena.hasPendingIncrementalUpload ||
           arenaState.translucentFluidArena.hasPendingFullRebuild;
}

} // namespace

void releaseTerrainTileGpuArenas(SDL_GPUDevice* device, TerrainTileGpuArenaState& arenaState) noexcept {
    archetypeFluid::detail::releaseStaticFluidStitchedIndexBuffer(device, arenaState.staticFluidIndexState);
    if (device != nullptr) {
        const auto releaseBuffer = [&](SDL_GPUBuffer* buffer) noexcept {
            if (buffer != nullptr) { SDL_ReleaseGPUBuffer(device, buffer); }
        };
        const auto releaseTransfer = [&](SDL_GPUTransferBuffer* transfer) noexcept {
            if (transfer != nullptr) { SDL_ReleaseGPUTransferBuffer(device, transfer); }
        };
        releaseTransfer(arenaState.volumetricArena.transferBuffer);
        releaseBuffer(arenaState.volumetricArena.indexBuffer);
        releaseBuffer(arenaState.volumetricArena.vertexStorageBuffer);
        releaseTransfer(arenaState.meshletArena.transferBuffer);
        releaseBuffer(arenaState.meshletArena.shellBlocksStorageBuffer);
        releaseBuffer(arenaState.meshletArena.indexBuffer);
        releaseBuffer(arenaState.meshletArena.vertexStorageBuffer);
        releaseTransfer(arenaState.opaqueFluidArena.transferBuffer);
        releaseBuffer(arenaState.opaqueFluidArena.vertexStorageBuffer);
        releaseTransfer(arenaState.translucentFluidArena.transferBuffer);
        releaseBuffer(arenaState.translucentFluidArena.vertexStorageBuffer);
    }
    arenaState = {};
}

void invalidateTerrainTileGpuArenas(TerrainTileGpuArenaState& arenaState) noexcept {
    arenaState.residentTiles.clear();
    arenaState.pendingAppendedKeys.clear();
    arenaState.volumetricArena.vertexHighWaterCount = arenaState.volumetricArena.indexHighWaterCount = 0U;
    arenaState.meshletArena.vertexHighWaterCount = arenaState.meshletArena.indexHighWaterCount =
        arenaState.meshletArena.shellBlockHighWaterCount = 0U;
    arenaState.opaqueFluidArena.vertexHighWaterCount = arenaState.translucentFluidArena.vertexHighWaterCount = 0U;
    clearPendingFlagsOnAllArenas(arenaState);
    arenaState.volumetricArena.requiresFullRebuild = arenaState.meshletArena.requiresFullRebuild =
        arenaState.opaqueFluidArena.requiresFullRebuild = arenaState.translucentFluidArena.requiresFullRebuild = true;
    arenaState.lastUploadedBytes = 0U;
}

bool uploadTerrainTilesToGpuArenas(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                   TerrainTileGpuArenaState& arenaState,
                                   std::span<const detail::CompiledTilePointer> uploadCandidates,
                                   const TerrainTileCpuCacheMap& tileCache, const TerrainTileKeySet& hotTileKeys,
                                   std::uint64_t currentFrameNumber, bool allowProgressiveStreaming,
                                   double uploadBudgetMilliseconds, bool& deferredGpuUploadOut,
                                   double* recordedUploadMillisecondsOut) {
    arenaState.lastUploadedBytes = 0U;
    deferredGpuUploadOut = false;
    if (device == nullptr || commandBuffer == nullptr) {
        return true;
    }
    if (!archetypeFluid::detail::ensureStaticFluidStitchedIndexBufferInitialized(device, commandBuffer,
                                                                                 arenaState.staticFluidIndexState)) {
        return false;
    }
    if (hasAnyPendingSubmission(arenaState)) {
        invalidateTerrainTileGpuArenas(arenaState);
    }

    const auto uploadStarted = std::chrono::steady_clock::now();
    const double resolvedBudgetMilliseconds =
        allowProgressiveStreaming
            ? (uploadBudgetMilliseconds >= 0.0
                   ? std::min(uploadBudgetMilliseconds, defaultTerrainTileUploadBudgetMilliseconds)
                   : defaultTerrainTileUploadBudgetMilliseconds)
            : -1.0;
    const std::size_t progressiveByteCap = allowProgressiveStreaming ? progressiveTerrainTileUploadByteCap : 0U;

    std::vector<detail::CompiledTilePointer> selectedTiles;
    selectedTiles.reserve(uploadCandidates.size());
    std::size_t accumulatedBytes = 0U;
    for (const detail::CompiledTilePointer& tile : uploadCandidates) {
        if (!tile || !tile->valid) { continue; }
        if (const auto iterator = arenaState.residentTiles.find(tile->key);
            iterator != arenaState.residentTiles.end() && iterator->second.atomicallyResident) {
            iterator->second.lastUsedFrame = currentFrameNumber;
            continue;
        }
        if (!tile->hasSolidGeometry && !tile->hasFluidGeometry) {
            arenaState.residentTiles.insert_or_assign(
                tile->key,
                TerrainTileGpuSlot{.key = tile->key, .atomicallyResident = true, .lastUsedFrame = currentFrameNumber});
            continue;
        }
        if (resolvedBudgetMilliseconds >= 0.0 && resolvedBudgetMilliseconds <= 0.0) {
            deferredGpuUploadOut = true;
            continue;
        }
        const std::size_t tileBytes = detail::estimateTileUploadBytes(*tile);
        const bool byteCapExceeded =
            progressiveByteCap > 0U && !selectedTiles.empty() && accumulatedBytes + tileBytes > progressiveByteCap;
        const bool timeCapExceeded =
            resolvedBudgetMilliseconds > 0.0 && !selectedTiles.empty() &&
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count() >=
                resolvedBudgetMilliseconds;
        if (byteCapExceeded || timeCapExceeded) { deferredGpuUploadOut = true; continue; }
        selectedTiles.push_back(tile);
        accumulatedBytes += tileBytes;
    }
    if (selectedTiles.empty()) { return true; }

    std::vector<detail::CompiledTilePointer> incomingVolumetric, incomingMeshlet, incomingOpaqueFluid,
        incomingTranslucentFluid;
    for (const detail::CompiledTilePointer& tile : selectedTiles) {
        if (tile->hasSolidGeometry) {
            (tile->key.representationKind == TerrainTileRepresentationKind::VolumetricDualContouring
                 ? incomingVolumetric
                 : incomingMeshlet)
                .push_back(tile);
        }
        if (tile->hasFluidGeometry) {
            if (tile->fluidTile.passKind == archetypeFluid::ArchetypeFluidPassKind::Opaque) {
                incomingOpaqueFluid.push_back(tile);
            } else if (tile->fluidTile.passKind == archetypeFluid::ArchetypeFluidPassKind::Translucent) {
                incomingTranslucentFluid.push_back(tile);
            }
        }
    }

    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileKeyHash> stagedVolumetric;
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::MeshletSolidSlot, TerrainTileKeyHash> stagedMeshlet;
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::FluidSlot, TerrainTileKeyHash> stagedFluid;
    std::size_t totalUploadedBytes = 0U;
    arenaState.pendingAppendedKeys.clear();
    if (!detail::uploadOrCompactVolumetricArena(device, commandBuffer, arenaState, incomingVolumetric, tileCache,
                                                hotTileKeys, stagedVolumetric, totalUploadedBytes) ||
        !detail::uploadOrCompactMeshletArena(device, commandBuffer, arenaState, incomingMeshlet, tileCache, hotTileKeys,
                                             stagedMeshlet, totalUploadedBytes) ||
        !detail::uploadOrCompactFluidArena(device, commandBuffer, arenaState, arenaState.opaqueFluidArena,
                                           archetypeFluid::ArchetypeFluidPassKind::Opaque, incomingOpaqueFluid,
                                           tileCache, hotTileKeys, stagedFluid, totalUploadedBytes) ||
        !detail::uploadOrCompactFluidArena(device, commandBuffer, arenaState, arenaState.translucentFluidArena,
                                           archetypeFluid::ArchetypeFluidPassKind::Translucent,
                                           incomingTranslucentFluid, tileCache, hotTileKeys, stagedFluid,
                                           totalUploadedBytes)) {
        return false;
    }

    for (const detail::CompiledTilePointer& tile : selectedTiles) {
        TerrainTileGpuSlot slot{
            .key = tile->key,
            .minimumCurvedMeters = tile->minimumCurvedMeters,
            .maximumCurvedMeters = tile->maximumCurvedMeters,
            .hasCurvedBounds = tile->hasCurvedBounds,
            .atomicallyResident = false,
            .lastUsedFrame = currentFrameNumber,
        };
        bool solidComplete = !tile->hasSolidGeometry;
        if (tile->hasSolidGeometry) {
            if (tile->key.representationKind == TerrainTileRepresentationKind::VolumetricDualContouring) {
                if (const auto iterator = stagedVolumetric.find(tile->key); iterator != stagedVolumetric.end()) {
                    slot.volumetricSolidSlot = std::move(iterator->second);
                    solidComplete = slot.volumetricSolidSlot.resident;
                }
            } else if (const auto iterator = stagedMeshlet.find(tile->key); iterator != stagedMeshlet.end()) {
                slot.meshletSolidSlot = iterator->second;
                solidComplete = slot.meshletSolidSlot.resident;
            }
        }
        bool fluidComplete = !tile->hasFluidGeometry;
        if (tile->hasFluidGeometry) {
            if (const auto iterator = stagedFluid.find(tile->key); iterator != stagedFluid.end()) {
                slot.fluidSlot = iterator->second;
                fluidComplete = slot.fluidSlot.resident;
            }
        }
        if (solidComplete && fluidComplete) {
            slot.atomicallyResident = true;
            arenaState.residentTiles.insert_or_assign(tile->key, std::move(slot));
            arenaState.pendingAppendedKeys.push_back(tile->key);
        }
    }
    arenaState.lastUploadedBytes = totalUploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

void finishTerrainTileGpuArenaSubmission(TerrainTileGpuArenaState& arenaState, bool wasSubmitted) noexcept {
    arenaState.staticFluidIndexState.initialized =
        arenaState.staticFluidIndexState.initialized ||
        (wasSubmitted && arenaState.staticFluidIndexState.pendingInitialization);
    arenaState.staticFluidIndexState.pendingInitialization = false;
    if (!wasSubmitted) {
        if (arenaState.volumetricArena.hasPendingFullRebuild || arenaState.meshletArena.hasPendingFullRebuild ||
            arenaState.opaqueFluidArena.hasPendingFullRebuild || arenaState.translucentFluidArena.hasPendingFullRebuild) {
            invalidateTerrainTileGpuArenas(arenaState);
            return;
        }
        for (const TerrainTileKey& key : arenaState.pendingAppendedKeys) { arenaState.residentTiles.erase(key); }
        if (arenaState.volumetricArena.hasPendingIncrementalUpload) {
            arenaState.volumetricArena.vertexHighWaterCount = arenaState.volumetricArena.previousVertexHighWaterCount;
            arenaState.volumetricArena.indexHighWaterCount = arenaState.volumetricArena.previousIndexHighWaterCount;
        }
        if (arenaState.meshletArena.hasPendingIncrementalUpload) {
            arenaState.meshletArena.vertexHighWaterCount = arenaState.meshletArena.previousVertexHighWaterCount;
            arenaState.meshletArena.indexHighWaterCount = arenaState.meshletArena.previousIndexHighWaterCount;
            arenaState.meshletArena.shellBlockHighWaterCount = arenaState.meshletArena.previousShellBlockHighWaterCount;
        }
        if (arenaState.opaqueFluidArena.hasPendingIncrementalUpload) {
            arenaState.opaqueFluidArena.vertexHighWaterCount = arenaState.opaqueFluidArena.previousVertexHighWaterCount;
        }
        if (arenaState.translucentFluidArena.hasPendingIncrementalUpload) {
            arenaState.translucentFluidArena.vertexHighWaterCount = arenaState.translucentFluidArena.previousVertexHighWaterCount;
        }
    }
    arenaState.pendingAppendedKeys.clear();
    clearPendingFlagsOnAllArenas(arenaState);
}

} // namespace derivean::render::terrainTileManager
