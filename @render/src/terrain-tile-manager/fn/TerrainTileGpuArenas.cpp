#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"

#include "archetype-fluid/fn/TileFluidGpuArenaTransfer.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/BuildCdlodStitchedIndices.hpp"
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

[[nodiscard]] bool hasAnyPendingSubmission(const TerrainTileGpuArenaState& arenaState) noexcept {
    return arenaState.cdlodArena.hasPendingIncrementalUpload || arenaState.cdlodArena.hasPendingFullRebuild ||
           arenaState.volumetricArena.hasPendingIncrementalUpload || arenaState.volumetricArena.hasPendingFullRebuild ||
           arenaState.opaqueFluidArena.hasPendingIncrementalUpload ||
           arenaState.opaqueFluidArena.hasPendingFullRebuild ||
           arenaState.translucentFluidArena.hasPendingIncrementalUpload ||
           arenaState.translucentFluidArena.hasPendingFullRebuild;
}

} // namespace

bool uploadTerrainTilesToGpuArenas(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                   TerrainTileGpuArenaState& arenaState,
                                   std::span<const detail::CompiledTilePointer> uploadCandidates,
                                   const TerrainTileBoundsSet& hotBounds, std::uint64_t currentFrameNumber,
                                   bool allowProgressiveStreaming, double uploadBudgetMilliseconds,
                                   bool& deferredGpuUploadOut, double* recordedUploadMillisecondsOut) {
    arenaState.lastUploadedBytes = 0U;
    deferredGpuUploadOut = false;
    if (device == nullptr || commandBuffer == nullptr) {
        return true;
    }
    if (!detail::ensureStaticCdlodStitchedIndexBufferInitialized(device, commandBuffer,
                                                                 arenaState.staticCdlodIndexState) ||
        !archetypeFluid::detail::ensureStaticFluidStitchedIndexBufferInitialized(device, commandBuffer,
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
    arenaState.pendingSlotMutations.clear();
    for (const detail::CompiledTilePointer& tile : uploadCandidates) {
        if (!tile || !tile->valid) {
            continue;
        }
        if (const auto iterator = arenaState.residentTiles.find(tile->boundsKey);
            iterator != arenaState.residentTiles.end() && iterator->second.atomicallyResident &&
            iterator->second.contentRevision == tile->contentRevision) {
            iterator->second.lastUsedFrame = currentFrameNumber;
            continue;
        }
        if (!tile->hasSolidGeometry && !tile->hasFluidGeometry) {
            std::optional<TerrainTileGpuSlot> previousSlot;
            if (const auto existing = arenaState.residentTiles.find(tile->boundsKey);
                existing != arenaState.residentTiles.end()) {
                previousSlot = existing->second;
            }
            arenaState.pendingSlotMutations.push_back({tile->boundsKey, std::move(previousSlot)});
            arenaState.residentTiles.insert_or_assign(tile->boundsKey,
                                                      TerrainTileGpuSlot{.boundsKey = tile->boundsKey,
                                                                         .contentRevision = tile->contentRevision,
                                                                         .representationKind = tile->representationKind,
                                                                         .atomicallyResident = true,
                                                                         .lastUsedFrame = currentFrameNumber});
            arenaState.residentTilePayloads.insert_or_assign(tile->boundsKey, tile);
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
        if (byteCapExceeded || timeCapExceeded) {
            deferredGpuUploadOut = true;
            continue;
        }
        selectedTiles.push_back(tile);
        accumulatedBytes += tileBytes;
    }
    if (selectedTiles.empty()) {
        return true;
    }

    TerrainTileBoundsSet incomingBounds;
    incomingBounds.reserve(selectedTiles.size() * 2U + 16U);
    std::vector<detail::CompiledTilePointer> incomingCdlod, incomingVolumetric, incomingOpaqueFluid,
        incomingTranslucentFluid;
    for (const detail::CompiledTilePointer& tile : selectedTiles) {
        incomingBounds.insert(tile->boundsKey);
        if (tile->hasSolidGeometry) {
            (tile->representationKind == TerrainTileRepresentationKind::CdlodHeightfield ? incomingCdlod
                                                                                         : incomingVolumetric)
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

    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::CdlodSolidSlot, TerrainTileBoundsKeyHash> stagedCdlod;
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileBoundsKeyHash>
        stagedVolumetric;
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::FluidSlot, TerrainTileBoundsKeyHash> stagedFluid;
    std::size_t totalUploadedBytes = 0U;
    if (!detail::uploadOrCompactCdlodArena(device, commandBuffer, arenaState, incomingCdlod, incomingBounds, hotBounds,
                                           stagedCdlod, totalUploadedBytes) ||
        !detail::uploadOrCompactVolumetricArena(device, commandBuffer, arenaState, incomingVolumetric, incomingBounds,
                                                hotBounds, stagedVolumetric, totalUploadedBytes) ||
        !detail::uploadOrCompactFluidArena(device, commandBuffer, arenaState, arenaState.opaqueFluidArena,
                                           archetypeFluid::ArchetypeFluidPassKind::Opaque, incomingOpaqueFluid,
                                           incomingBounds, hotBounds, stagedFluid, totalUploadedBytes) ||
        !detail::uploadOrCompactFluidArena(device, commandBuffer, arenaState, arenaState.translucentFluidArena,
                                           archetypeFluid::ArchetypeFluidPassKind::Translucent,
                                           incomingTranslucentFluid, incomingBounds, hotBounds, stagedFluid,
                                           totalUploadedBytes)) {
        return false;
    }

    for (const detail::CompiledTilePointer& tile : selectedTiles) {
        TerrainTileGpuSlot slot{
            .boundsKey = tile->boundsKey,
            .contentRevision = tile->contentRevision,
            .representationKind = tile->representationKind,
            .minimumCurvedMeters = tile->minimumCurvedMeters,
            .maximumCurvedMeters = tile->maximumCurvedMeters,
            .hasCurvedBounds = tile->hasCurvedBounds,
            .atomicallyResident = false,
            .lastUsedFrame = currentFrameNumber,
        };
        bool solidComplete = !tile->hasSolidGeometry;
        if (tile->hasSolidGeometry) {
            if (tile->representationKind == TerrainTileRepresentationKind::CdlodHeightfield) {
                if (const auto iterator = stagedCdlod.find(tile->boundsKey); iterator != stagedCdlod.end()) {
                    slot.cdlodSolidSlot = iterator->second;
                    solidComplete = slot.cdlodSolidSlot.resident;
                }
            } else if (const auto iterator = stagedVolumetric.find(tile->boundsKey);
                       iterator != stagedVolumetric.end()) {
                slot.volumetricSolidSlot = std::move(iterator->second);
                solidComplete = slot.volumetricSolidSlot.resident;
            }
        }
        bool fluidComplete = !tile->hasFluidGeometry;
        if (tile->hasFluidGeometry) {
            if (const auto iterator = stagedFluid.find(tile->boundsKey); iterator != stagedFluid.end()) {
                slot.fluidSlot = iterator->second;
                fluidComplete = slot.fluidSlot.resident;
            }
        }
        if (solidComplete && fluidComplete) {
            slot.atomicallyResident = true;
            std::optional<TerrainTileGpuSlot> previousSlot;
            if (const auto existing = arenaState.residentTiles.find(tile->boundsKey);
                existing != arenaState.residentTiles.end()) {
                previousSlot = existing->second;
            }
            arenaState.pendingSlotMutations.push_back({tile->boundsKey, std::move(previousSlot)});
            arenaState.residentTiles.insert_or_assign(tile->boundsKey, std::move(slot));
            arenaState.residentTilePayloads.insert_or_assign(tile->boundsKey, tile);
        }
    }
    arenaState.lastUploadedBytes = totalUploadedBytes;
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    return true;
}

} // namespace derivean::render::terrainTileManager
