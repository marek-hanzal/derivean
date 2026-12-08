#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdio>
#include <memory>

namespace derivean::application::test {

bool verifyDepartureLedgerSurvivesCancelledShift(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::simulation;
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

    GpuSimulationResources resources{};
    SurfaceRegionPersistenceState persistence{};
    const auto releaseResources = [&persistence](GpuSimulationResources* resourcesToRelease) {
        discardPendingAsyncSurfaceCacheCapture(*resourcesToRelease, persistence);
        releaseGpuSimulationResources(*resourcesToRelease);
    };
    const std::unique_ptr<GpuSimulationResources, decltype(releaseResources)> resourceOwner{&resources, releaseResources};
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources) ||
        !publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    resetSurfaceRegionPersistence(persistence, worldState, true, &resources);

    constexpr float expectedDepartureVolumeCubicMeters = 7.0f;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departureLedger{};
    departureLedger.front().cumulativeBoundaryVolumeCubicMetersHigh = expectedDepartureVolumeCubicMeters;
    if (!uploadSurfaceBoundaryLedgerBlocking(resources, departureLedger)) {
        return false;
    }

    constexpr double distantLandingMeters = 45'000.0;
    const auto originAnchor = worldState.surfaceAnchor;
    const auto distantDirection = engine::voxel::convertLocalOffsetToPlanetDirection(
        originAnchor, distantLandingMeters, 0.0
    );
    for (const auto& direction : {distantDirection, originAnchor.anchorDirection}) {
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(worldState, direction);
        preparePendingSurfaceTransition(resources, persistence, worldState);
        if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
            std::fprintf(stderr, "[test-237] Setup landing did not settle.\n");
            return false;
        }
    }

    auto& history = persistence.activeRegionHistory;
    if (!history.hasDepartureBoundaryLedger || !history.appliedShifts.empty() ||
        readSurfaceBoundaryVolumeCubicMeters(history.departureBoundaryLedger.front()) != expectedDepartureVolumeCubicMeters) {
        std::fprintf(stderr, "[test-237] Setup cache return did not restore the departure checkpoint.\n");
        return false;
    }

    constexpr float shiftEastMeters = 4.0f;
    engine::world::moveSurfaceCameraAndReanchor(worldState, shiftEastMeters, 0.0f, 0.0f);
    const auto shiftedAnchor = worldState.surfaceAnchor;
    const auto recordShift = [&]() -> SDL_GPUCommandBuffer* {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer != nullptr) {
            dispatchFrameSimulation(
                commandBuffer, resources, persistence, worldState, 0.0,
                worldState.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
            );
        }
        return commandBuffer;
    };
    SDL_GPUCommandBuffer* cancelledCommandBuffer = recordShift();
    if (cancelledCommandBuffer == nullptr) {
        return false;
    }
    const bool shiftWasRecorded = history.appliedShifts.size() == 1U && worldState.pendingGpuShiftEastMeters == 0.0;
    if (!SDL_CancelGPUCommandBuffer(cancelledCommandBuffer)) {
        return false;
    }
    trackSubmittedFence(resources, persistence, nullptr, false, &worldState);

    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> readbackLedger{};
    const bool checkpointSurvived = history.hasDepartureBoundaryLedger &&
        readSurfaceBoundaryVolumeCubicMeters(history.departureBoundaryLedger.front()) == expectedDepartureVolumeCubicMeters;
    const bool shiftWasRequeued = history.appliedShifts.empty() &&
        history.currentAnchor.grainOriginEastMeters == originAnchor.grainOriginEastMeters &&
        worldState.pendingGpuShiftEastMeters == shiftEastMeters;
    const bool liveLedgerSurvived = downloadSurfaceBoundaryLedger(resources, readbackLedger) &&
        readSurfaceBoundaryVolumeCubicMeters(readbackLedger.front()) == expectedDepartureVolumeCubicMeters;

    // Model the empty ledger of a rebuilt region and let the production zero-work replay
    // restore it from the checkpoint, just as on an evicted return with no events or shifts.
    if (!uploadSurfaceBoundaryLedgerBlocking(resources, {})) {
        return false;
    }
    const auto currentEventIndex = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    worldState.surfaceAnchor = history.currentAnchor;
    queueOrCompleteSurfaceReplay(
        resources, persistence, worldState, history.currentAnchor, currentEventIndex, currentEventIndex, {}, true
    );
    worldState.surfaceAnchor = shiftedAnchor;
    const bool replayRestoredLedger = worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        !persistence.replayState.isActive &&
        downloadSurfaceBoundaryLedger(resources, readbackLedger) &&
        readSurfaceBoundaryVolumeCubicMeters(readbackLedger.front()) == expectedDepartureVolumeCubicMeters;
    const double replayedVolumeCubicMeters = readSurfaceBoundaryVolumeCubicMeters(readbackLedger.front());

    SDL_GPUCommandBuffer* retriedCommandBuffer = recordShift();
    if (retriedCommandBuffer == nullptr) {
        return false;
    }
    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(retriedCommandBuffer);
    trackSubmittedFence(resources, persistence, submittedFence, false, &worldState);
    const bool committedShiftInvalidatedCheckpoint = submittedFence != nullptr &&
        history.appliedShifts.size() == 1U && worldState.pendingGpuShiftEastMeters == 0.0 &&
        !history.hasDepartureBoundaryLedger;
    const bool passed = shiftWasRecorded && shiftWasRequeued && checkpointSurvived && liveLedgerSurvived &&
        replayRestoredLedger && committedShiftInvalidatedCheckpoint;
    std::printf(
        "[test-237] recorded=%d requeued=%d checkpoint=%d liveLedger=%d replayVolume=%.1f m3 retryInvalidated=%d (%s)\n",
        shiftWasRecorded, shiftWasRequeued, checkpointSurvived, liveLedgerSurvived, replayedVolumeCubicMeters,
        committedShiftInvalidatedCheckpoint, passed ? "PASS" : "FAIL"
    );
    if (!passed) {
        return false;
    }

    // Seed a confirmed same-epoch journal one entry short of compaction. Each
    // shift moves far enough for the final suffix to replace every domain.
    constexpr std::size_t confirmedShiftCount = 63U;
    constexpr float compactionShiftEastMeters = 16'384.0f;
    const double journalExtentMeters = confirmedShiftCount * static_cast<double>(compactionShiftEastMeters);
    history.creationAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        worldState.planetGrid, history.currentAnchor, -journalExtentMeters, 0.0
    );
    history.creationAnchor.grainOriginEastMeters = history.currentAnchor.grainOriginEastMeters - journalExtentMeters;
    const double journalOriginEastMeters = history.creationAnchor.grainOriginEastMeters;
    auto recordedAnchor = history.creationAnchor;
    history.appliedShifts.clear();
    for (std::size_t shiftIndex = 0U; shiftIndex < confirmedShiftCount; ++shiftIndex) {
        const double nextGrainOriginEastMeters = recordedAnchor.grainOriginEastMeters + compactionShiftEastMeters;
        recordedAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
            worldState.planetGrid, recordedAnchor, compactionShiftEastMeters, 0.0
        );
        recordedAnchor.grainOriginEastMeters = nextGrainOriginEastMeters;
        auto& recordedShift = history.appliedShifts.emplace_back();
        recordedShift.deltaEastMeters = compactionShiftEastMeters;
        recordedShift.targetAnchor = recordedAnchor;
    }
    history.hasDepartureBoundaryLedger = true;
    history.departureLedgerShiftCount = confirmedShiftCount;
    history.departureBoundaryLedger = departureLedger;

    engine::world::moveSurfaceCameraAndReanchor(worldState, compactionShiftEastMeters, 0.0f, 0.0f);
    SDL_GPUCommandBuffer* cancelledCompactionBuffer = recordShift();
    if (cancelledCompactionBuffer == nullptr) {
        return false;
    }
    const std::size_t recordedShiftCount = history.appliedShifts.size();
    if (!SDL_CancelGPUCommandBuffer(cancelledCompactionBuffer)) {
        return false;
    }
    trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
    const std::size_t restoredShiftCount = history.appliedShifts.size();
    const bool restoredJournalOrigin = history.creationAnchor.grainOriginEastMeters == journalOriginEastMeters;
    const bool restoredCheckpoint = history.hasDepartureBoundaryLedger &&
        history.departureLedgerShiftCount == restoredShiftCount &&
        readSurfaceBoundaryVolumeCubicMeters(history.departureBoundaryLedger.front()) == expectedDepartureVolumeCubicMeters;

    SDL_GPUCommandBuffer* retriedCompactionBuffer = recordShift();
    if (retriedCompactionBuffer == nullptr) {
        return false;
    }
    SDL_GPUFence* compactionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(retriedCompactionBuffer);
    trackSubmittedFence(resources, persistence, compactionFence, false, &worldState);
    const std::size_t compactedShiftCount = history.appliedShifts.size();
    const bool compactionCommitted = compactionFence != nullptr && compactedShiftCount < confirmedShiftCount &&
        !history.hasDepartureBoundaryLedger && worldState.pendingGpuShiftEastMeters == 0.0;
    const bool compactionPassed = recordedShiftCount == confirmedShiftCount + 1U &&
        restoredShiftCount == confirmedShiftCount && restoredJournalOrigin && restoredCheckpoint && compactionCommitted;
    std::printf(
        "[test-237] journal shifts %zu -> %zu -> %zu -> %zu, restored checkpoint=%d (%s)\n",
        confirmedShiftCount, recordedShiftCount, restoredShiftCount, compactedShiftCount,
        restoredCheckpoint, compactionPassed ? "PASS" : "FAIL"
    );
    return compactionPassed;
}

} // namespace derivean::application::test
