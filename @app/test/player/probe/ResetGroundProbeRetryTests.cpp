// The faulted reset probe and a clean reset share the same stepped landing and compare ground publication (276 lines).
#include "player/probe/ResetGroundProbeRetryTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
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

bool verifyResetGroundProbeRetry(const render::device::GraphicsDevice& graphicsDevice) {
    // D4 (#112 P2 Finding 1): Reset after hot-cache return to the 4.0 m D0 step where reset ground
    // height differs intentionally by > 10 m (~ -11.360 m vs +4.000 m). When the immediate reset origin
    // probe fails (temporarily missing readback slot), reset must stay pending and ungrounded without
    // publishing stale generation-3 camera height; once restored, both retry and normal GPU readback
    // must publish the exact generation-4 GPU height and grounded camera elevation.
    auto createHotCachedStepResources = [&](engine::world::SimulationWorldState& targetWorld,
                                            render::simulation::GpuSimulationResources& targetResources,
                                            render::simulation::SurfaceRegionPersistenceState& targetPersistence) -> bool {
        targetWorld = engine::world::createInitialSimulationWorld(42ULL);
        targetWorld.planetConfiguration.initialMeanTemperatureKelvin = 1000.0;
        targetWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        targetWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            targetWorld.planetGrid, targetWorld.planetConfiguration
        );
        targetWorld.currentPlanetState = targetWorld.initialPlanetState;
        targetWorld.latestPlanetDiagnostics = derivean::simulation::planet::computePlanetDiagnostics(
            targetWorld.planetGrid, targetWorld.planetConfiguration, targetWorld.initialPlanetState
        );
        targetWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::SurfaceVoxels);

        if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, targetWorld, targetResources)) {
            return false;
        }
        targetWorld.requiresGpuPlanetReset = false;
        targetWorld.requiresGpuSurfaceReset = false;
        targetResources.surfaceResetDomainsInitializedAnchorGeneration = 0ULL;
        targetResources.activeRecordingCommandBuffer = nullptr;
        targetResources.preRecordPlanetElapsedSeconds = targetWorld.elapsedSimulationSeconds;
        targetResources.preRecordPlanetStepCount = targetWorld.completedSimulationSteps;
        targetResources.gpuPlanetCommittedElapsedSeconds = targetWorld.elapsedSimulationSeconds;
        targetResources.gpuPlanetCommittedStepCount = targetWorld.completedSimulationSteps;
        if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(targetResources, targetWorld, false)) {
            render::simulation::releaseGpuSimulationResources(targetResources);
            return false;
        }
        render::simulation::resetSurfaceRegionPersistence(targetPersistence, targetWorld, true);

        std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
        if (!render::simulation::downloadActiveSurfaceStates(targetResources, stepSurfaceCells)) {
            render::simulation::releaseGpuSimulationResources(targetResources);
            return false;
        }
        const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
        const float planetReferenceDepthMeters =
            static_cast<float>(targetWorld.planetConfiguration.referenceFluidDepthMeters);
        for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
            for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
                auto& cell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
                cell.bedrockElevationMeters = (eastCell >= 256U) ? 4.0f : 0.0f;
                cell.fluidDepthMeters = domain0ReferenceDepthMeters;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                cell.solidFraction = 1.0f;
            }
        }
        if (!render::simulation::uploadActiveSurfaceStatesBlocking(targetResources, stepSurfaceCells)) {
            render::simulation::releaseGpuSimulationResources(targetResources);
            return false;
        }

        const auto siteDirection = targetWorld.surfaceAnchor.anchorDirection;
        const auto antipodalDirection = derivean::simulation::math::scaleVector(siteDirection, -1.0);
        engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(targetWorld, antipodalDirection);
        render::simulation::preparePendingSurfaceTransition(targetResources, targetPersistence, targetWorld);
        engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(targetWorld, siteDirection);
        render::simulation::preparePendingSurfaceTransition(targetResources, targetPersistence, targetWorld);
        return targetWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
               targetWorld.surfaceAnchorGeneration == 3ULL &&
               std::abs(targetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 4.0f) < 1.0e-4f;
    };

    auto runSingleResetFrame = [&](render::simulation::GpuSimulationResources& targetResources,
                                   render::simulation::SurfaceRegionPersistenceState& targetPersistence,
                                   engine::world::SimulationWorldState& targetWorld) -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        render::simulation::dispatchFrameSimulation(
            commandBuffer,
            targetResources,
            targetPersistence,
            targetWorld,
            0.0,
            targetWorld.cameraState.surfacePositionMeters,
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        const bool includedProbe = targetResources.lastDispatchedIncludedProbe;
        const std::uint32_t dispatchedSlot = targetResources.lastDispatchedProbeSlot;
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        targetResources.activeRecordingCommandBuffer = nullptr;
        targetResources.lastDispatchedIncludedProbe = false;
        targetResources.recordedPlanetReadback.reset();
        if (submittedFence == nullptr) {
            return false;
        }
        if (includedProbe) {
            if (targetResources.probeFences[dispatchedSlot] != nullptr) {
                SDL_ReleaseGPUFence(targetResources.gpuDevice, targetResources.probeFences[dispatchedSlot]);
            }
            targetResources.probeFences[dispatchedSlot] = submittedFence;
            targetResources.probeSequences[dispatchedSlot] = targetResources.nextProbeSequence++;
            render::simulation::harvestCompletedProbeSlots(targetResources, targetWorld, true);
        } else {
            SDL_WaitForGPUFences(targetResources.gpuDevice, true, &submittedFence, 1U);
            SDL_ReleaseGPUFence(targetResources.gpuDevice, submittedFence);
        }
        return true;
    };

    // Control reset without fault injection establishes the authoritative generation-4 GPU ground height.
    engine::world::SimulationWorldState controlResetWorld{};
    render::simulation::GpuSimulationResources controlResetResources{};
    render::simulation::SurfaceRegionPersistenceState controlResetPersistence{};
    if (!createHotCachedStepResources(controlResetWorld, controlResetResources, controlResetPersistence)) {
        render::simulation::releaseGpuSimulationResources(controlResetResources);
        return false;
    }
    engine::world::resetSimulationWorld(controlResetWorld);
    const bool controlResetDispatched =
        runSingleResetFrame(controlResetResources, controlResetPersistence, controlResetWorld);
    const float expectedResetFootMeters =
        controlResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
    const float expectedResetCameraHeightMeters = controlResetWorld.cameraState.surfacePositionMeters.y;
    render::simulation::releaseGpuSimulationResources(controlResetResources);
    if (!controlResetDispatched ||
        controlResetWorld.requiresGpuSurfaceReset ||
        !controlResetWorld.playerLocomotion.isGrounded ||
        controlResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 4ULL ||
        std::abs(expectedResetFootMeters - 4.0f) < 10.0f ||
        std::abs(
            expectedResetCameraHeightMeters -
            (expectedResetFootMeters + controlResetWorld.cameraState.eyeHeightAboveSurfaceMeters)
        ) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 Finding 1 control reset): reqReset=%d grounded=%d gen=%llu foot=%.3f camY=%.3f\n",
            controlResetWorld.requiresGpuSurfaceReset ? 1 : 0,
            controlResetWorld.playerLocomotion.isGrounded ? 1 : 0,
            static_cast<unsigned long long>(controlResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            expectedResetFootMeters,
            expectedResetCameraHeightMeters
        );
        return false;
    }

    // Fault-injected reset: disable the active probe readback slot during reset attempt 1, then restore and retry.
    engine::world::SimulationWorldState faultedResetWorld{};
    render::simulation::GpuSimulationResources faultedResetResources{};
    render::simulation::SurfaceRegionPersistenceState faultedResetPersistence{};
    if (!createHotCachedStepResources(faultedResetWorld, faultedResetResources, faultedResetPersistence)) {
        render::simulation::releaseGpuSimulationResources(faultedResetResources);
        return false;
    }
    // Start camera above the 4 m step so we also verify reset does not overwrite camera height from stale gen-3 probe.
    const float preResetCameraHeightMeters = 25.0f;
    faultedResetWorld.cameraState.surfacePositionMeters.y = preResetCameraHeightMeters;

    engine::world::resetSimulationWorld(faultedResetWorld);
    const std::uint32_t blockedProbeSlot = faultedResetResources.nextProbeBufferIndex;
    SDL_GPUTransferBuffer* savedProbeDownloadBuffer =
        faultedResetResources.probeDownloadBuffers[blockedProbeSlot];
    faultedResetResources.probeDownloadBuffers[blockedProbeSlot] = nullptr;

    const bool faultedAttemptDispatched =
        runSingleResetFrame(faultedResetResources, faultedResetPersistence, faultedResetWorld);
    faultedResetResources.probeDownloadBuffers[blockedProbeSlot] = savedProbeDownloadBuffer;

    // Stepping locomotion while the new-generation reset probe is still pending must keep the
    // player ungrounded rather than snapping onto the stale generation-3 surface height.
    engine::player::PlayerLocomotionCommand idleLocomotionCommand{};
    engine::player::stepPlayerLocomotion(faultedResetWorld, idleLocomotionCommand, 1.0 / 60.0);

    if (!faultedAttemptDispatched ||
        !faultedResetWorld.requiresGpuSurfaceReset ||
        faultedResetWorld.playerLocomotion.isGrounded ||
        faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 3ULL ||
        std::abs(faultedResetWorld.cameraState.surfacePositionMeters.y - preResetCameraHeightMeters) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 Finding 1 faulted attempt): reqReset=%d grounded=%d probeGen=%llu camY=%.3f (exp %.3f)\n",
            faultedResetWorld.requiresGpuSurfaceReset ? 1 : 0,
            faultedResetWorld.playerLocomotion.isGrounded ? 1 : 0,
            static_cast<unsigned long long>(faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            faultedResetWorld.cameraState.surfacePositionMeters.y,
            preResetCameraHeightMeters
        );
        render::simulation::releaseGpuSimulationResources(faultedResetResources);
        return false;
    }

    // Retry with the probe download slot restored: must publish exact generation-4 GPU ground and grounded camera Y.
    const bool retryAttemptDispatched =
        runSingleResetFrame(faultedResetResources, faultedResetPersistence, faultedResetWorld);
    render::simulation::releaseGpuSimulationResources(faultedResetResources);
    if (!retryAttemptDispatched ||
        faultedResetWorld.requiresGpuSurfaceReset ||
        !faultedResetWorld.playerLocomotion.isGrounded ||
        faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration != 4ULL ||
        std::abs(
            faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - expectedResetFootMeters
        ) > 1.0e-4f ||
        std::abs(
            faultedResetWorld.cameraState.surfacePositionMeters.y - expectedResetCameraHeightMeters
        ) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#112 P2 Finding 1 retry): reqReset=%d grounded=%d probeGen=%llu foot=%.3f (exp %.3f) camY=%.3f (exp %.3f)\n",
            faultedResetWorld.requiresGpuSurfaceReset ? 1 : 0,
            faultedResetWorld.playerLocomotion.isGrounded ? 1 : 0,
            static_cast<unsigned long long>(faultedResetWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
            expectedResetFootMeters,
            faultedResetWorld.cameraState.surfacePositionMeters.y,
            expectedResetCameraHeightMeters
        );
        return false;
    }
    std::printf(
        "[test-gpu] #112 P2 Finding 1 (reset probe fault & retry): faulted=(reqReset=1, grounded=0, gen=3) -> retry=(reqReset=0, grounded=1, gen=4, foot=%.3f m, camY=%.3f m)\n",
        faultedResetWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
        faultedResetWorld.cameraState.surfacePositionMeters.y
    );
    return true;
}

} // namespace derivean::application::test::replay_contract
