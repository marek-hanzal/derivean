// Cohesive reset transaction recording staging, publication and delayed grounding on one GPU frame (271 lines).
#include "frame/fn/ApplyGpuReset.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"

#include "surface/fn/BackupSurfacePersistenceForPlanetReset.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "gpu/fn/BuildGpuPlanetBuffers.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "planet/type/PlanetContinuousSample.hpp"
#include "planet/fn/UploadPlanetReset.hpp"
#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <cstdio>
#include <utility>

namespace derivean::render::simulation {

namespace {

SurfaceAnchorInteriorColumn sampleInitialPlanetHostInteriorColumn(
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    // Reuse the single authoritative host interior column contract against initialPlanetState
    // without mutating worldState.currentPlanetState if GPU reset upload fails (#134).
    std::swap(worldState.currentPlanetState, worldState.initialPlanetState);
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, surfaceAnchor);
    std::swap(worldState.currentPlanetState, worldState.initialPlanetState);
    return initialInteriorColumn;
}

} // namespace

bool applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return !worldState.requiresGpuPlanetReset;
    }

    if (worldState.requiresGpuPlanetReset) {
        const bool needsJointSurfaceInitialization =
            worldState.requiresGpuSurfaceReset &&
            (resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration);

        const auto resetPlanetCellStates =
            engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        const auto resetPlanetMantleLayerStates =
            engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
        const SurfaceAnchorInteriorColumn resetAnchorInteriorColumn =
            sampleInitialPlanetHostInteriorColumn(worldState, worldState.surfaceAnchor);

        const std::uint32_t nextPlanetBufferIndex = selectWritablePlanetBufferIndex(resources);
        const std::uint32_t nextAnchorInteriorBufferIndex =
            selectWritableSurfaceAnchorInteriorBufferIndex(resources);
        const std::uint32_t nextSurfaceBufferIndex = selectWritableSurfaceBufferIndex(resources);
        const std::uint32_t nextBoundaryLedgerBufferIndex =
            selectWritableDomainBoundaryLedgerBufferIndex(resources);

        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroBoundaryLedger{};
        derivean::simulation::planet::PlanetContinuousSample resetAnchorSample{};
        engine::gpu::SurfacePlanetSpatialPatch resetSpatialPatch{};
        if (needsJointSurfaceInitialization) {
            if (resources.surfaceInitializeDomainsPipeline == nullptr ||
                resources.materialTableBuffer == nullptr ||
                resources.surfacePlanetPatchBuffer == nullptr ||
                resources.surfaceCellStateBuffers[nextSurfaceBufferIndex] == nullptr ||
                resources.domainBoundaryLedgerBuffers[nextBoundaryLedgerBufferIndex] == nullptr ||
                resources.ledgerUploadStagingBuffer == nullptr) {
                std::fprintf(
                    stderr,
                    "[render] Atomic GPU joint reset preflight failed; preserving pending reset for retry.\n"
                );
                return false;
            }
            resetAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.initialPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            resetSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.initialPlanetState,
                worldState.surfaceAnchor
            );
        }

        if (!uploadPlanetResetStateWithinCommandBuffer(
                commandBuffer,
                resources,
                nextPlanetBufferIndex,
                nextAnchorInteriorBufferIndex,
                resetPlanetCellStates,
                resetPlanetMantleLayerStates,
                resetAnchorInteriorColumn,
                needsJointSurfaceInitialization,
                nextBoundaryLedgerBufferIndex,
                needsJointSurfaceInitialization ? &zeroBoundaryLedger : nullptr,
                (needsJointSurfaceInitialization && resetSpatialPatch.hasSpatialSamples)
                    ? &resetSpatialPatch
                    : nullptr
            )) {
            std::fprintf(
                stderr,
                "[render] Atomic GPU reset upload failed; preserving pending reset for retry.\n"
            );
            return false;
        }

        if (needsJointSurfaceInitialization) {
            if (!dispatchSurfaceInitializeDomains(
                    commandBuffer,
                    resources,
                    worldState.planetConfiguration,
                    resetAnchorSample.specificEnthalpyEquivalentKelvin,
                    worldState.initialPlanetState.primaryFluidMaterial,
                    worldState.surfaceAnchor,
                    worldState.elapsedSimulationSeconds,
                    resetAnchorSample.fluidDepthMeters,
                    resetSpatialPatch.hasSpatialSamples ? &resetSpatialPatch : nullptr,
                    nextSurfaceBufferIndex,
                    false
                )) {
                std::fprintf(
                    stderr,
                    "[render] Atomic GPU joint surface initialization failed; preserving pending reset for retry.\n"
                );
                return false;
            }
        }

        if (resources.pendingPlanetReadbackFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
            retirePlanetReadbackFence(resources);
        }

        resources.recordedPlanetReadback.reset();
        FrameSubmissionRollbackSnapshot savedFrameSnapshot = persistence.pendingFrameSubmissionSnapshot;
        PlanetResetPersistenceBackup savedPersistenceBackup =
            capturePlanetResetPersistenceBackup(resources, persistence, worldState);

        beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
        if (resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex >=
            GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount) {
            resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex =
                resources.activeSurfaceAnchorInteriorBufferIndex;
        }
        resources.activePlanetBufferIndex = nextPlanetBufferIndex;
        resources.activeSurfaceAnchorInteriorBufferIndex = nextAnchorInteriorBufferIndex;
        const std::uint64_t resetPublishedGeneration = resources.nextPlanetReadbackGeneration++;
        resources.publishedPlanetReadbackGeneration = resetPublishedGeneration;
        savedFrameSnapshot.recordedPlanetReset = true;
        savedFrameSnapshot.planetResetPublishedGeneration = resetPublishedGeneration;
        const auto initialResetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
            worldState.initialPlanetState.elapsedSimulationClock,
            worldState.initialPlanetState.elapsedTimeSeconds
        );
        resources.gpuPlanetCommittedClock = initialResetClock;
        resources.gpuPlanetCommittedElapsedSeconds = derivean::simulation::time::toTotalSeconds(initialResetClock);
        resources.gpuPlanetCommittedStepCount = worldState.initialPlanetState.completedStepCount;
        resources.planetContinuumStepDurationSeconds = 0.0;
        // Guarantee planet reset and any subsequent surface reset consume the exact same initial epoch (#75).
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.currentPlanetState.elapsedSimulationClock = initialResetClock;
        worldState.currentPlanetState.elapsedTimeSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        worldState.lastSynchronizedPlanetClock = initialResetClock;
        worldState.lastSyncedPlanetTimeSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
        persistence.pendingFrameSubmissionSnapshot = savedFrameSnapshot;
        persistence.pendingPlanetResetPersistenceBackup = std::move(savedPersistenceBackup);
        worldState.requiresGpuPlanetReset = false;

        if (needsJointSurfaceInitialization) {
            if (resources.protectedPreRecordSurfaceBufferIndex >= GpuSimulationResources::kSurfaceBufferSlotCount) {
                resources.protectedPreRecordSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
            }
            if (resources.protectedPreRecordDomainBoundaryLedgerBufferIndex >=
                GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount) {
                resources.protectedPreRecordDomainBoundaryLedgerBufferIndex =
                    resources.activeDomainBoundaryLedgerBufferIndex;
            }
            resources.activeSurfaceBufferIndex = nextSurfaceBufferIndex;
            resources.activeDomainBoundaryLedgerBufferIndex = nextBoundaryLedgerBufferIndex;
            resources.domainShiftRemainderEastMeters.fill(0.0);
            resources.domainShiftRemainderNorthMeters.fill(0.0);
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            resources.surfaceResetDomainsInitializedAnchorGeneration = worldState.surfaceAnchorGeneration;
            persistence.pendingFrameSubmissionSnapshot.recordedSurfaceResetInitialization = true;
            return true;
        }
    }

    if (worldState.requiresGpuSurfaceReset) {
        const bool domainsAlreadyInitializedForGeneration =
            (resources.surfaceResetDomainsInitializedAnchorGeneration == worldState.surfaceAnchorGeneration);
        const bool surfaceResetPendingOnThisCommandBuffer =
            (resources.activeRecordingCommandBuffer == commandBuffer) &&
            persistence.pendingFrameSubmissionSnapshot.isValid &&
            persistence.pendingFrameSubmissionSnapshot.commandBuffer == commandBuffer &&
            persistence.pendingFrameSubmissionSnapshot.recordedSurfaceResetInitialization;

        if (!domainsAlreadyInitializedForGeneration) {
            const auto resetAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            const engine::gpu::SurfacePlanetSpatialPatch resetSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor
            );
            const SurfaceAnchorInteriorColumn resetSurfaceInteriorColumn =
                sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
            if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
                    resources,
                    worldState.planetConfiguration,
                    resetAnchorSample.specificEnthalpyEquivalentKelvin,
                    worldState.currentPlanetState.primaryFluidMaterial,
                    worldState.surfaceAnchor,
                    worldState.elapsedSimulationSeconds,
                    resetAnchorSample.fluidDepthMeters,
                    resetSpatialPatch.hasSpatialSamples ? &resetSpatialPatch : nullptr,
                    resetSurfaceInteriorColumn,
                    true
                )) {
                worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
                worldState.playerLocomotion.isGrounded = false;
                return true;
            }
            resources.domainShiftRemainderEastMeters.fill(0.0);
            resources.domainShiftRemainderNorthMeters.fill(0.0);
            worldState.pendingGpuShiftEastMeters = 0.0;
            worldState.pendingGpuShiftNorthMeters = 0.0;
            FrameSubmissionRollbackSnapshot preservedFrameSnapshot = persistence.pendingFrameSubmissionSnapshot;
            PlanetResetPersistenceBackup preservedPersistenceBackup =
                std::move(persistence.pendingPlanetResetPersistenceBackup);
            resetSurfaceRegionPersistence(persistence, worldState, false, &resources);
            persistence.pendingFrameSubmissionSnapshot = preservedFrameSnapshot;
            persistence.pendingPlanetResetPersistenceBackup = std::move(preservedPersistenceBackup);
            resources.surfaceResetDomainsInitializedAnchorGeneration = worldState.surfaceAnchorGeneration;
        } else if (surfaceResetPendingOnThisCommandBuffer) {
            // Surface initialization was recorded on this still-open command buffer; defer probe
            // grounding until this command buffer submits and publishes its probe result (#134).
            return true;
        }
        // Defer publishing reset grounding and height until an authoritative GPU readback succeeds for the
        // new anchor generation (#112 P2).
        if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, false)) {
            worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
            worldState.playerLocomotion.isGrounded = false;
            return true;
        }
        applyAuthoritativeSurfaceResetGrounding(resources, worldState);
    }

    return true;
}

} // namespace derivean::render::simulation
