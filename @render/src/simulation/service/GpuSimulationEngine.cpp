#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "planet/fn/DispatchOrbitalTimeWarp.hpp"
#include "planet/fn/TransferPlanetSnapshot.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "thermal/fn/DispatchRadiativeTimeJump.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceCoupling.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "replay/fn/MeasureResidentReplayMemory.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

namespace derivean::render::simulation {

GpuSimulationEngine::~GpuSimulationEngine() {
    shutdown();
}

bool GpuSimulationEngine::initialize(
    const device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState
) {
    // Compile and validate the authoritative production Pass DAGs from the active PlanetConfiguration
    // before creating GPU pipelines, and retain the compiled plan directly inside resources_ to drive dispatch (#136).
    if (!synchronizeProductionSimulationPlan(resources_, worldState.planetConfiguration)) {
        return false;
    }
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources_)) {
        return false;
    }
    replayTimingObserver_.configureDevice(resources_.gpuDevice);
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    const auto initialWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const double initialWorldElapsedSeconds = derivean::simulation::time::toTotalSeconds(initialWorldClock);
    resources_.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
    resources_.activeRecordingCommandBuffer = nullptr;
    resources_.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
    resources_.protectedPreRecordSurfaceBufferIndex = GpuSimulationResources::kSurfaceBufferSlotCount;
    resources_.protectedPreRecordDomainBoundaryLedgerBufferIndex =
        GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount;
    resources_.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
        GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount;
    resources_.preRecordPlanetClock = initialWorldClock;
    resources_.preRecordPlanetElapsedSeconds = initialWorldElapsedSeconds;
    resources_.preRecordPlanetStepCount = worldState.completedSimulationSteps;
    resources_.preRecordPlanetContinuumStepDurationSeconds = 0.0;
    resources_.gpuPlanetCommittedClock = initialWorldClock;
    resources_.gpuPlanetCommittedElapsedSeconds = initialWorldElapsedSeconds;
    resources_.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
    resources_.planetContinuumStepDurationSeconds = 0.0;
    if (!publishAuthoritativeGpuOriginFootProbe(resources_, worldState, false)) {
        shutdown();
        return false;
    }
    resetSurfaceRegionPersistence(persistence_, worldState, true, &resources_);
    return true;
}

void GpuSimulationEngine::shutdown() noexcept {
    replayTimingObserver_.stop();
    discardPendingAsyncSurfaceCacheCapture(resources_, persistence_);
    releaseGpuSimulationResources(resources_);
    persistence_ = SurfaceRegionPersistenceState{};
}

void GpuSimulationEngine::preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState) {
    harvestCompletedReplayTimingSubmissions(resources_, persistence_, &replayTimingObserver_, false);
    // The CPU reset already cancelled the landing. The GPU reset transaction owns the old replay and caches.
    if (!worldState.requiresGpuPlanetReset) {
        simulation::preparePendingSurfaceTransition(resources_, persistence_, worldState);
    }
}

bool GpuSimulationEngine::beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState
) {
    return simulation::beginFrameSubmission(commandBuffer, resources_, persistence_, worldState);
}

void GpuSimulationEngine::dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    simulation::dispatchTwoWaySurfaceCoupling(commandBuffer, resources_);
}

void GpuSimulationEngine::dispatchRadiativeTimeJump(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    worldState.pendingRadiativeTimeJumpSeconds +=
        dispatchRadiativeTimeJumpOnResources(commandBuffer, resources_, persistence_, worldState, jumpDeltaSeconds);
}

std::uint32_t GpuSimulationEngine::dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumMacroStepsPerFrame
) {
    return simulation::dispatchOrbitalTimeWarpBudget(
        commandBuffer, resources_, persistence_, worldState, maximumMacroStepsPerFrame
    );
}

bool GpuSimulationEngine::downloadActiveSurfaceStates(
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
) const {
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, true);
    return simulation::downloadActiveSurfaceStates(resources_, outStates);
}

bool GpuSimulationEngine::downloadActivePlanetAndMantleStates(
    std::vector<engine::gpu::GpuPlanetCellState>& outputPlanetCellStates,
    std::vector<engine::gpu::GpuPlanetMantleLayerState>& outputPlanetMantleLayerStates,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) const {
    if (resources_.gpuDevice == nullptr || resources_.planetCellCount == 0U) {
        return false;
    }
    outputPlanetCellStates.resize(resources_.planetCellCount);
    outputPlanetMantleLayerStates.resize(resources_.planetCellCount);
    const std::uint32_t planetStateByteCount =
        resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t residentPlanetBufferIndex =
        unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources_.activeRecordingCommandBuffer
            ? resources_.protectedPreRecordPlanetBufferIndex
            : resources_.activePlanetBufferIndex;
    return simulation::downloadPlanetStateAndMantleBlocking(
        resources_,
        residentPlanetBufferIndex,
        outputPlanetCellStates.data(),
        planetStateByteCount,
        outputPlanetMantleLayerStates.data(),
        mantleLayerByteCount
    );
}

bool GpuSimulationEngine::uploadSurfaceStatesBlocking(std::span<const engine::gpu::GpuSurfaceCellState> states) {
    return uploadActiveSurfaceStatesBlocking(resources_, states);
}

bool GpuSimulationEngine::downloadSurfaceBoundaryLedger(
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) const {
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, true);
    return simulation::downloadSurfaceBoundaryLedger(resources_, outLedger);
}

bool GpuSimulationEngine::uploadSurfaceBoundaryLedgerBlocking(
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) {
    return simulation::uploadSurfaceBoundaryLedgerBlocking(resources_, ledger);
}

bool GpuSimulationEngine::syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState) {
    return simulation::syncCurrentPlanetStateBlocking(resources_, worldState);
}

bool GpuSimulationEngine::applyLocalSurfaceModification(
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceLocalModification& modification
) {
    return simulation::commitLocalSurfaceModification(resources_, persistence_, worldState, modification);
}

std::size_t GpuSimulationEngine::retainedShiftHistoryBytes() const noexcept {
    return simulation::computeRetainedShiftHistoryBytes(persistence_);
}

ResidentReplayMemoryAccounting GpuSimulationEngine::residentReplayMemoryAccounting() const noexcept {
    return simulation::computeResidentReplayMemoryAccounting(persistence_);
}

bool GpuSimulationEngine::dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    return simulation::dispatchFrameSimulation(
        commandBuffer,
        resources_,
        persistence_,
        worldState,
        stepDeltaSeconds,
        cameraRayOriginMeters,
        cameraRayDirectionUnit,
        requestPlanetDiagnosticsReadback
    );
}

void GpuSimulationEngine::trackSubmittedFence(
    SDL_GPUFence* submittedFence,
    bool includedPlanetDiagnosticsCopy,
    engine::world::SimulationWorldState* worldState,
    bool observeOrbitalTimeJumpCompletion
) noexcept {
    resolveGpuFrameSubmissionFence(
        resources_,
        persistence_,
        &replayTimingObserver_,
        submittedFence,
        includedPlanetDiagnosticsCopy,
        worldState,
        observeOrbitalTimeJumpCompletion
    );
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    harvestCompletedReplayTimingSubmissions(resources_, persistence_, &replayTimingObserver_, waitForCompletion);
    advancePendingAsyncSurfaceCacheCapture(resources_, persistence_, waitForCompletion);

    // Harvest every completed slot in the 4-slot probe ring via the shared generation-checked helper (#110 P1).
    harvestCompletedProbeSlots(resources_, worldState, waitForCompletion);
    if (worldState.pendingCrosshairTeleport) {
        engine::player::completePendingCrosshairTeleport(worldState);
    }

    // Harvest completed async planet+mantle readback atomically (cells + mantle + epoch + diagnostics + generation, #142).
    harvestCompletedPlanetReadback(resources_, worldState, waitForCompletion);
    retireOrbitalTimeJumpFence(resources_, waitForCompletion);
    retireCompletedSubmissionFences(resources_, waitForCompletion);
}

} // namespace derivean::render::simulation
