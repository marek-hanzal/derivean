#include "simulation/fn/SurfaceRegionReplay.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"

#include <algorithm>

namespace derivean::render::simulation {

namespace {

void publishProvisionalReplayArrivalHeight(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState
) noexcept {
    // Provisional height for the single frame between multi-frame replay completion on an open command buffer
    // and the authoritative SurfaceProbe readback encoded on that exact same command buffer (#112).
    const auto arrivalSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const auto arrivalEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        arrivalSample.specificEnthalpyEquivalentKelvin,
        worldState.currentPlanetState.primaryFluidMaterial
    );
    const bool differentiationActive =
        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat &&
        worldState.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy;
    const double crustMaturityScale =
        differentiationActive ? std::clamp(arrivalSample.chemicalCrustThicknessMeters / 200.0, 0.0, 1.0) : 0.0;
    const double solidScale =
        (1.0 - derivean::simulation::material::computeMobileLiquidFraction(arrivalEq.solidFraction)) *
        crustMaturityScale;
    const auto reliefParams =
        engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
    const double reliefM = (solidScale > 0.0)
        ? (solidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
              reliefParams, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
          ))
        : 0.0;
    const float footH = static_cast<float>(arrivalSample.surfaceElevationOffsetMeters + reliefM);
    resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
    resources.latestProbeResult.probeAnchorGeneration = worldState.surfaceAnchorGeneration;
    resources.latestProbeResult.playerFootSurfaceHeightMeters = footH;
    resources.latestProbeResult.footEastSurfaceHeightMeters = footH;
    resources.latestProbeResult.footWestSurfaceHeightMeters = footH;
    resources.latestProbeResult.footNorthSurfaceHeightMeters = footH;
    resources.latestProbeResult.footSouthSurfaceHeightMeters = footH;
    resources.latestProbeResult.footSolidFraction = static_cast<float>(arrivalEq.solidFraction);
    resources.publishedProbeSequence = resources.nextProbeSequence++;
    resources.snapCameraToNextOriginProbe = true;
    worldState.latestSurfaceProbeResult = resources.latestProbeResult;
    worldState.cameraState.surfacePitchRadians = -0.14f;
    worldState.cameraState.surfacePositionMeters = glm::vec3{
        0.0f, footH + worldState.cameraState.eyeHeightAboveSurfaceMeters, 0.0f
    };
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
}

} // namespace

void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maxReplayEvents
) {
    auto& replay = persistence.replayState;
    if (!replay.isActive || commandBuffer == nullptr) {
        return;
    }
    if (replay.deferReplayWorkThisFrame) {
        replay.deferReplayWorkThisFrame = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }

    const std::uint64_t totalEvents = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());
    std::uint32_t executedThisCall = 0U;

    auto restoreDepartureLedgerIfReached = [&]() noexcept {
        if (!replay.hasDepartureBoundaryLedger ||
            replay.replayEventCursor != replay.departureLedgerEventIndex ||
            replay.shiftHistoryCursor != replay.departureLedgerShiftCount) {
            return;
        }
        const std::uint32_t ledgerBytes =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice,
            commandBuffer,
            resources.domainBoundaryLedgerBuffer,
            resources.ledgerUploadStagingBuffer,
            replay.departureBoundaryLedger.data(),
            ledgerBytes
        );
        replay.hasDepartureBoundaryLedger = false;
    };

    restoreDepartureLedgerIfReached();

    // Budget recorded surface shifts alongside simulation events (#74) so arbitrarily long same-epoch
    // shift histories (evicted sites or queued redirects) never drain unboundedly inside one frame.
    // Every replayed event uses replay.replayAnchor rather than worldState.surfaceAnchor (#81).
    while (executedThisCall < maxReplayEvents) {
        if (replay.shiftHistoryCursor < replay.replayShifts.size() &&
            replay.replayShifts[replay.shiftHistoryCursor].eventIndex <= replay.replayEventCursor) {
            const RecordedSurfaceShift& recordedShift = replay.replayShifts[replay.shiftHistoryCursor];
            const engine::gpu::GpuCrustReliefParams replayCrustRelief =
                engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, recordedShift.targetAnchor);
            engine::gpu::SurfacePlanetSpatialPatch reconstructedPatch{};
            if (recordedShift.hasSpatialPatch) {
                reconstructedPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                    worldState.planetGrid,
                    worldState.planetConfiguration,
                    recordedShift.primaryFluidMaterial,
                    recordedShift.targetAnchor,
                    recordedShift.planetSnapshotEpoch,
                    persistence.recordedPlanetCellSnapshots
                );
            }
            dispatchSurfaceShift(
                commandBuffer,
                resources,
                recordedShift.deltaEastMeters,
                recordedShift.deltaNorthMeters,
                recordedShift.planetFallbackState,
                recordedShift.planetFallbackSpecificEnthalpyEquivalentKelvin,
                recordedShift.planetThermalColumnDepthMeters,
                reconstructedPatch.hasSpatialSamples ? &reconstructedPatch : nullptr,
                &replayCrustRelief
            );
            replay.replayAnchor = recordedShift.targetAnchor;
            if (recordedShift.updatesInteriorColumn) {
                uploadSurfaceAnchorInteriorWithinCommandBuffer(
                    commandBuffer, resources, recordedShift.targetInteriorColumn
                );
            }
            ++replay.shiftHistoryCursor;
            restoreDepartureLedgerIfReached();
            ++executedThisCall;
            continue;
        }

        if (replay.replayEventCursor < totalEvents) {
            const CommittedSimulationEvent& event =
                persistence.committedSimulationEvents[static_cast<std::size_t>(replay.replayEventCursor)];
            if (event.isRadiativeCoolingEvent) {
                dispatchSurfaceRadiativeCoolingPass(
                    commandBuffer,
                    resources,
                    worldState,
                    replay.replayAnchor,
                    event.startElapsedSeconds,
                    event.deltaSeconds
                );
            } else {
                dispatchSurfacePhysicsSubsteps(
                    commandBuffer,
                    resources,
                    worldState,
                    replay.replayAnchor,
                    event.startElapsedSeconds,
                    event.deltaSeconds
                );
                if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
                    worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
                    dispatchSurfaceRadiativeCoolingPass(
                        commandBuffer,
                        resources,
                        worldState,
                        replay.replayAnchor,
                        event.startElapsedSeconds,
                        event.deltaSeconds
                    );
                }
            }
            ++replay.replayEventCursor;
            restoreDepartureLedgerIfReached();
            ++executedThisCall;
            continue;
        }

        break;
    }

    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;

    if (allEventsReplayed && allDueShiftsReplayed) {
        replay.isActive = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        publishProvisionalReplayArrivalHeight(resources, worldState);
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
    } else {
        const std::uint64_t totalEventWork =
            (totalEvents > replay.replayStartEventIndex) ? (totalEvents - replay.replayStartEventIndex) : 0ULL;
        const std::uint64_t completedEventWork =
            (replay.replayEventCursor > replay.replayStartEventIndex)
                ? (replay.replayEventCursor - replay.replayStartEventIndex)
                : 0ULL;
        const std::uint64_t totalWork =
            std::max<std::uint64_t>(1ULL, totalEventWork + static_cast<std::uint64_t>(replay.replayShifts.size()));
        const std::uint64_t completedWork =
            completedEventWork + static_cast<std::uint64_t>(replay.shiftHistoryCursor);
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            std::clamp(static_cast<double>(completedWork) / static_cast<double>(totalWork), 0.0, 0.99);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
}

void queueOrCompleteSurfaceReplay(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& initialReplayAnchor,
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay,
    bool restoreDepartureBoundaryLedger
) {
    const bool applyDepartureLedger =
        restoreDepartureBoundaryLedger && persistence.activeRegionHistory.hasDepartureBoundaryLedger;
    const std::uint64_t remainingEvents =
        (executedStepCount > replayStartEvent) ? (executedStepCount - replayStartEvent) : 0ULL;
    const std::uint64_t totalWorkItems = remainingEvents + static_cast<std::uint64_t>(shiftsToReplay.size());
    if (totalWorkItems == 0ULL) {
        if (applyDepartureLedger) {
            uploadSurfaceBoundaryLedgerBlocking(resources, persistence.activeRegionHistory.departureBoundaryLedger);
        }
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
        return;
    }

    persistence.replayState.isActive = true;
    persistence.replayState.replayEventCursor = replayStartEvent;
    persistence.replayState.replayStartEventIndex = replayStartEvent;
    persistence.replayState.shiftHistoryCursor = 0U;
    persistence.replayState.replayAnchor = initialReplayAnchor;
    persistence.replayState.replayShifts = std::move(shiftsToReplay);
    persistence.replayState.hasDepartureBoundaryLedger = applyDepartureLedger;
    persistence.replayState.departureLedgerEventIndex =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerEventIndex : 0ULL;
    persistence.replayState.departureLedgerShiftCount =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerShiftCount : 0U;
    persistence.replayState.departureBoundaryLedger =
        applyDepartureLedger
            ? persistence.activeRegionHistory.departureBoundaryLedger
            : std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>{};
    worldState.pendingSurfaceTransition.isReplayInProgress = true;
    worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
    worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;

    if (totalWorkItems <= static_cast<std::uint64_t>(persistence.replayStepBudgetPerFrame)) {
        SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        advanceReplayBudgetOnCommandBuffer(
            replayCommandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, fence);
        }
        publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
    }
}

} // namespace derivean::render::simulation
