// The warm-slot fixture verifies a failed slice and replay before testing allocation reuse (258 lines).
#include "surface/persistence/DepartureCapturePartialOverwriteTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyDepartureCapturePartialOverwrite(const render::device::GraphicsDevice& graphicsDevice) {
    // C5f (#111 review P2): Partial-overwrite abort on slice 2 of a warm reused LRU cache slot
    // must permanently invalidate that slot (never re-exposing the half-overwritten old region
    // to Path A), force clean Path B reconstruction on return, and reuse the warm allocation next.
    engine::world::SimulationWorldState partialAbortWorld =
        engine::world::createInitialSimulationWorld(42ULL);
    partialAbortWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationResources partialAbortResources{};
    render::simulation::SurfaceRegionPersistenceState partialAbortPersistence{};
    if (!render::simulation::initializeGpuSimulationResources(
            graphicsDevice, partialAbortWorld, partialAbortResources
        ) ||
        !render::simulation::publishAuthoritativeGpuOriginFootProbe(
            partialAbortResources, partialAbortWorld, false
        )) {
        render::simulation::releaseGpuSimulationResources(partialAbortResources);
        return false;
    }
    render::simulation::resetSurfaceRegionPersistence(
        partialAbortPersistence, partialAbortWorld, true, &partialAbortResources
    );

    // Record 256 shifts at Site A so returning to evicted Site A starts a multi-frame Path B
    // replay with an active async departing-region capture into a warm LRU slot.
    for (int shiftIndex = 0; shiftIndex < 256; ++shiftIndex) {
        partialAbortWorld.surfaceAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            partialAbortWorld.planetGrid, partialAbortWorld.surfaceAnchor, 4.0, 0.0
        );
        partialAbortWorld.pendingGpuShiftEastMeters += 4.0;
        SDL_GPUCommandBuffer* shiftCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::dispatchFrameSimulation(
            shiftCmd,
            partialAbortResources,
            partialAbortPersistence,
            partialAbortWorld,
            0.0,
            glm::vec3{0.0f, 2.0f, 0.0f},
            glm::vec3{0.0f, -0.5f, -0.866f},
            false
        );
        SDL_GPUFence* shiftFence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCmd);
        if (shiftFence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &shiftFence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), shiftFence);
        }
        render::simulation::commitPendingReplaySubmission(partialAbortPersistence);
        partialAbortPersistence.pendingFrameSubmissionSnapshot =
            render::simulation::FrameSubmissionRollbackSnapshot{};
    }
    const auto evictedSiteADirection = partialAbortWorld.surfaceAnchor.anchorDirection;

    // Visit 5 distant sites so the 4-slot LRU cache holds distantSites[0..3] (evicting Site A)
    // and we are standing on distantSites[4]. Record the clean authoritative surface of
    // distantSites[0] (the oldest LRU slot that will be targeted next).
    const derivean::simulation::math::Vector3Double distantDirections[5] = {
        derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
        derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
    };
    std::vector<engine::gpu::GpuSurfaceCellState> cleanOldestSlotReferenceStates;
    for (int siteIndex = 0; siteIndex < 5; ++siteIndex) {
        engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(partialAbortWorld, distantDirections[siteIndex]);
        render::simulation::preparePendingSurfaceTransition(
            partialAbortResources, partialAbortPersistence, partialAbortWorld
        );
        if (siteIndex == 0 &&
            !render::simulation::downloadActiveSurfaceStates(
                partialAbortResources, cleanOldestSlotReferenceStates
            )) {
            render::simulation::discardPendingAsyncSurfaceCacheCapture(
                partialAbortResources, partialAbortPersistence
            );
            render::simulation::releaseGpuSimulationResources(partialAbortResources);
            return false;
        }
    }

    // Plant a distinct +5.0 m bedrock sentinel in cell 0 of distantSites[0]'s cached RAM slot
    // (matching the reviewer's exact repro) so any erroneous Path A hit on the half-overwritten
    // slot would either surface the overwritten cell (0 m vs 5 m) or a hybrid buffer.
    std::size_t oldestSlotIndex = partialAbortPersistence.surfaceRegionCache.size();
    for (std::size_t slotIndex = 0U;
         slotIndex < partialAbortPersistence.surfaceRegionCache.size();
         ++slotIndex) {
        const auto& cachedSlot = partialAbortPersistence.surfaceRegionCache[slotIndex];
        const double alignment = std::clamp(
            derivean::simulation::math::computeDotProduct(
                cachedSlot.surfaceAnchor.anchorDirection, distantDirections[0]
            ),
            -1.0,
            1.0
        );
        if (std::acos(alignment) * partialAbortWorld.planetConfiguration.planetRadiusMeters < 1.0) {
            oldestSlotIndex = slotIndex;
            break;
        }
    }
    if (oldestSlotIndex >= partialAbortPersistence.surfaceRegionCache.size()) {
        render::simulation::discardPendingAsyncSurfaceCacheCapture(
            partialAbortResources, partialAbortPersistence
        );
        render::simulation::releaseGpuSimulationResources(partialAbortResources);
        return false;
    }
    const float cleanCellZeroBedrockMeters = cleanOldestSlotReferenceStates[0U].bedrockElevationMeters;
    partialAbortPersistence.surfaceRegionCache[oldestSlotIndex]
        .surfaceCellStates[0U]
        .bedrockElevationMeters = cleanCellZeroBedrockMeters + 5.0f;
    partialAbortPersistence.surfaceRegionCache[oldestSlotIndex]
        .surfaceCellStates[200000U]
        .bedrockElevationMeters = cleanCellZeroBedrockMeters + 5.0f;

    // Trigger budgeted 256-shift return to evicted Site A -> begins async capture of
    // distantSites[4] into warm slot `oldestSlotIndex` (previously distantSites[0]).
    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(partialAbortWorld, evictedSiteADirection);
    render::simulation::preparePendingSurfaceTransition(
        partialAbortResources, partialAbortPersistence, partialAbortWorld
    );
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    // Slice 1 succeeds: overwrites the first 131,072 cells of warm slot `oldestSlotIndex`.
    const std::size_t targetedWarmSlotIndex =
        partialAbortPersistence.pendingAsyncCacheCapture.targetCacheSlotIndex;
    render::simulation::advancePendingAsyncSurfaceCacheCapture(
        partialAbortResources, partialAbortPersistence, false
    );
    const bool slice1OverwroteWarmSlot =
        (targetedWarmSlotIndex == oldestSlotIndex) &&
        partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
        (partialAbortPersistence.pendingAsyncCacheCapture.copiedCellCount ==
         render::simulation::PendingAsyncSurfaceCacheCapture::kCellsPerHarvestSlice) &&
        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].hasValidSnapshot;

    // Slice 2 fails: simulate transfer-buffer map failure on the second slice.
    partialAbortPersistence.pendingAsyncCacheCapture.harvestedSliceThisFrame = false;
    SDL_GPUTransferBuffer* savedSurfaceDownloadBuffer = partialAbortResources.surfaceDownloadBuffer;
    partialAbortResources.surfaceDownloadBuffer = nullptr;
    render::simulation::advancePendingAsyncSurfaceCacheCapture(
        partialAbortResources, partialAbortPersistence, false
    );
    partialAbortResources.surfaceDownloadBuffer = savedSurfaceDownloadBuffer;

    const bool abortedSlotInvalidatedCleanly =
        !partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].hasValidSnapshot &&
        !partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].isAsyncCaptureInProgress &&
        (partialAbortPersistence.surfaceRegionCache[oldestSlotIndex].surfaceCellStates.size() ==
         engine::gpu::gpuSurfaceTotalCellCount);

    // Returning to distantSites[0] MUST NOT hit the corrupted half-overwritten RAM slot via
    // Path A (which would carry the +5.0 m sentinel in cell 200,000 and distantSites[4] in cell 0);
    // it must rebuild distantSites[0] cleanly via Path B bit-exact with cleanOldestSlotReferenceStates.
    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(partialAbortWorld, distantDirections[0]);
    render::simulation::preparePendingSurfaceTransition(
        partialAbortResources, partialAbortPersistence, partialAbortWorld
    );
    std::vector<engine::gpu::GpuSurfaceCellState> recoveredOldestSiteStates;
    const bool recoveredOldestSiteBitExact =
        !partialAbortPersistence.replayState.isActive &&
        (partialAbortWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) &&
        render::simulation::downloadActiveSurfaceStates(
            partialAbortResources, recoveredOldestSiteStates
        ) &&
        (std::memcmp(
             recoveredOldestSiteStates.data(),
             cleanOldestSlotReferenceStates.data(),
             cleanOldestSlotReferenceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
         ) == 0);

    // Confirm the invalidated warm slot is reused in place on the next departure without growing > 4.
    engine::world::switchActiveViewMode(partialAbortWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(partialAbortWorld, evictedSiteADirection);
    render::simulation::preparePendingSurfaceTransition(
        partialAbortResources, partialAbortPersistence, partialAbortWorld
    );
    const bool reusedInvalidatedWarmSlotInPlace =
        partialAbortPersistence.pendingAsyncCacheCapture.isActive &&
        (partialAbortPersistence.pendingAsyncCacheCapture.targetCacheSlotIndex == oldestSlotIndex) &&
        (partialAbortPersistence.surfaceRegionCache.size() == 4U);

    render::simulation::discardPendingAsyncSurfaceCacheCapture(
        partialAbortResources, partialAbortPersistence
    );
    render::simulation::releaseGpuSimulationResources(partialAbortResources);

    const bool partialAbortPassed =
        slice1OverwroteWarmSlot &&
        abortedSlotInvalidatedCleanly &&
        recoveredOldestSiteBitExact &&
        reusedInvalidatedWarmSlotInPlace;
    std::printf(
        "[test-gpu] #111 review P2 C5f partial-overwrite slice-2 abort: "
        "slice1=%d invalidated=%d pathBRecoveredBitExact=%d reusedWarmSlot=%d\n",
        slice1OverwroteWarmSlot ? 1 : 0,
        abortedSlotInvalidatedCleanly ? 1 : 0,
        recoveredOldestSiteBitExact ? 1 : 0,
        reusedInvalidatedWarmSlotInPlace ? 1 : 0
    );
    if (!partialAbortPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5f partial-overwrite slice-2 abort exposed corrupted cache slot!)\n"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
