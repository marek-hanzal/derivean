#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/fn/ComputeGreatCircleDistance.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>

namespace derivean::render::simulation {

namespace {

void releasePendingAsyncCaptureFence(
    SDL_GPUDevice* gpuDevice,
    PendingAsyncSurfaceCacheCapture& capture
) noexcept {
    if (gpuDevice != nullptr && capture.downloadFence != nullptr) {
        // Always wait on the fence before release so SDL3 D3D12 purges submittedCommandBuffers
        // cleanly before returning the fence to availableFences (#107, #111).
        SDL_WaitForGPUFences(gpuDevice, true, &capture.downloadFence, 1U);
        SDL_ReleaseGPUFence(gpuDevice, capture.downloadFence);
    }
    capture.downloadFence = nullptr;
    capture.isDownloadSignaled = false;
}

void applyHarvestedDepartureLedgerToHistories(
    SurfaceRegionPersistenceState& persistence,
    const PendingAsyncSurfaceCacheCapture& capture
) noexcept {
    if (computeGreatCircleDistanceMeters(
            persistence.activeRegionHistory.currentAnchor.anchorDirection,
            capture.departingAnchor.anchorDirection,
            capture.planetRadiusMeters
        ) < 1.0) {
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = true;
        persistence.activeRegionHistory.departureLedgerEventIndex = capture.savedCompletedStepCount;
        persistence.activeRegionHistory.departureLedgerShiftCount = capture.departingShiftCount;
        persistence.activeRegionHistory.departureBoundaryLedger = capture.harvestedBoundaryLedger;
    }
    for (VisitedSurfaceRegionHistory& existingHistory : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existingHistory.currentAnchor.anchorDirection,
                capture.departingAnchor.anchorDirection,
                capture.planetRadiusMeters
            ) < 1.0) {
            existingHistory.hasDepartureBoundaryLedger = true;
            existingHistory.departureLedgerEventIndex = capture.savedCompletedStepCount;
            existingHistory.departureLedgerShiftCount = capture.departingShiftCount;
            existingHistory.departureBoundaryLedger = capture.harvestedBoundaryLedger;
            break;
        }
    }
}

} // namespace

void abortPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    auto& capture = persistence.pendingAsyncCacheCapture;
    if (!capture.isActive) {
        return;
    }
    releasePendingAsyncCaptureFence(resources.gpuDevice, capture);
    if (capture.targetCacheSlotIndex < persistence.surfaceRegionCache.size()) {
        CachedSurfaceRegion& targetSlot = persistence.surfaceRegionCache[capture.targetCacheSlotIndex];
        if (capture.copiedCellCount == 0U) {
            if (capture.isAppendedSlot &&
                capture.targetCacheSlotIndex + 1U == persistence.surfaceRegionCache.size()) {
                persistence.surfaceRegionCache.pop_back();
            } else {
                targetSlot.isAsyncCaptureInProgress = false;
            }
        } else {
            // Partial overwrite already modified targetSlot.surfaceCellStates: keep the warm region allocation
            // for future reuse, but permanently invalidate its snapshot metadata so findCached never returns a
            // half-overwritten hybrid region (#111 P2).
            targetSlot.hasValidSnapshot = false;
            targetSlot.isAsyncCaptureInProgress = false;
            targetSlot.lastUsedSequenceNumber = 0ULL;
        }
    }
    capture = PendingAsyncSurfaceCacheCapture{};
}

void advancePendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    bool waitForCompletion
) {
    auto& capture = persistence.pendingAsyncCacheCapture;
    if (!capture.isActive) {
        return;
    }
    // Enforce a single 8 MiB harvest slice per desktop frame even when both pollCompletedReadbacks(false)
    // and preparePendingSurfaceTransition() execute in the same frame (#111 P3).
    if (!waitForCompletion && capture.harvestedSliceThisFrame) {
        return;
    }
    if (resources.gpuDevice == nullptr ||
        resources.surfaceDownloadBuffer == nullptr ||
        resources.ledgerDownloadBuffer == nullptr ||
        resources.surfaceAnchorInteriorDownloadBuffer == nullptr ||
        capture.targetCacheSlotIndex >= persistence.surfaceRegionCache.size()) {
        abortPendingAsyncSurfaceCacheCapture(resources, persistence);
        return;
    }

    if (!capture.isDownloadSignaled) {
        if (capture.downloadFence == nullptr) {
            capture.isDownloadSignaled = true;
        } else if (waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &capture.downloadFence, 1U);
            capture.isDownloadSignaled = true;
        } else if (SDL_QueryGPUFence(resources.gpuDevice, capture.downloadFence)) {
            capture.isDownloadSignaled = true;
        } else {
            return;
        }
    }

    if (!capture.hasHarvestedLedgerAndInterior) {
        constexpr std::uint32_t ledgerBytes =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        constexpr std::uint32_t anchorInteriorBytes = static_cast<std::uint32_t>(sizeof(SurfaceAnchorInteriorColumn));

        void* mappedLedger = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer, false);
        if (mappedLedger == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        std::memcpy(capture.harvestedBoundaryLedger.data(), mappedLedger, ledgerBytes);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.ledgerDownloadBuffer);

        void* mappedInterior =
            SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer, false);
        if (mappedInterior == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        std::memcpy(&capture.harvestedInteriorColumn, mappedInterior, anchorInteriorBytes);
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceAnchorInteriorDownloadBuffer);

        applyHarvestedDepartureLedgerToHistories(persistence, capture);
        capture.hasHarvestedLedgerAndInterior = true;
    }

    constexpr std::size_t totalCellCount = static_cast<std::size_t>(engine::gpu::gpuSurfaceTotalCellCount);
    CachedSurfaceRegion& targetSlot = persistence.surfaceRegionCache[capture.targetCacheSlotIndex];
    if (capture.copiedCellCount < totalCellCount) {
        const std::size_t remainingCells = totalCellCount - capture.copiedCellCount;
        const std::size_t sliceCellCount = waitForCompletion
            ? remainingCells
            : std::min(remainingCells, PendingAsyncSurfaceCacheCapture::kCellsPerHarvestSlice);

        const std::size_t targetEndCellCount = capture.copiedCellCount + sliceCellCount;
        void* mappedSurface = SDL_MapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer, false);
        if (mappedSurface == nullptr) {
            abortPendingAsyncSurfaceCacheCapture(resources, persistence);
            return;
        }
        // Invalidate any prior snapshot in targetSlot BEFORE mutating its first cell so a subsequent slice
        // failure can never expose a partially overwritten old region (#111 P2).
        targetSlot.hasValidSnapshot = false;
        targetSlot.lastUsedSequenceNumber = 0ULL;
        const auto* sourceCells =
            static_cast<const engine::gpu::GpuSurfaceCellState*>(mappedSurface) + capture.copiedCellCount;
        if (targetSlot.surfaceCellStates.size() == capture.copiedCellCount) {
            // Cold slot: copy directly into reserved capacity without redundant zero-initialization (#111 Pass 2).
            if (targetSlot.surfaceCellStates.capacity() < totalCellCount) {
                targetSlot.surfaceCellStates.reserve(totalCellCount);
            }
            targetSlot.surfaceCellStates.insert(
                targetSlot.surfaceCellStates.end(),
                sourceCells,
                sourceCells + sliceCellCount
            );
        } else {
            // Warm reused slot: overwrite existing region storage in place (zero VirtualAlloc/VirtualFree).
            if (targetSlot.surfaceCellStates.size() < targetEndCellCount) {
                targetSlot.surfaceCellStates.resize(targetEndCellCount);
            }
            std::memcpy(
                targetSlot.surfaceCellStates.data() + capture.copiedCellCount,
                sourceCells,
                sliceCellCount * sizeof(engine::gpu::GpuSurfaceCellState)
            );
        }
        SDL_UnmapGPUTransferBuffer(resources.gpuDevice, resources.surfaceDownloadBuffer);
        capture.copiedCellCount = targetEndCellCount;
        if (!waitForCompletion) {
            capture.harvestedSliceThisFrame = true;
        }
    }

    if (capture.copiedCellCount >= totalCellCount) {
        targetSlot.surfaceAnchor = capture.departingAnchor;
        targetSlot.savedCompletedStepCount = capture.savedCompletedStepCount;
        targetSlot.savedShiftCount = capture.departingShiftCount;
        targetSlot.savedMaximumModificationIdentifier = capture.departingMaximumModificationIdentifier;
        targetSlot.savedElapsedTimeSeconds = capture.savedElapsedTimeSeconds;
        targetSlot.savedElapsedClock = capture.savedElapsedClock;
        targetSlot.lastUsedSequenceNumber = capture.cacheAccessSequenceNumber;
        targetSlot.domainShiftRemainderEastMeters = capture.domainShiftRemainderEastMeters;
        targetSlot.domainShiftRemainderNorthMeters = capture.domainShiftRemainderNorthMeters;
        targetSlot.boundaryLedger = capture.harvestedBoundaryLedger;
        targetSlot.interiorColumn = capture.harvestedInteriorColumn;
        targetSlot.savedSiteMaterializationStates = std::move(capture.departingSiteMaterializationStates);
        targetSlot.savedSiteMaterializedModificationCounts =
            std::move(capture.departingSiteMaterializedModificationCounts);
        targetSlot.hasValidSnapshot = true;
        targetSlot.isAsyncCaptureInProgress = false;

        releasePendingAsyncCaptureFence(resources.gpuDevice, capture);
        capture = PendingAsyncSurfaceCacheCapture{};
    }
}

void discardPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    abortPendingAsyncSurfaceCacheCapture(resources, persistence);
}

} // namespace derivean::render::simulation
