#include "surface/reanchor/LiveShiftRollbackFixture.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "SurfaceHostBoundaryFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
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

bool anchorsMatchExactly(
    const engine::voxel::SurfaceAnchor& leftAnchor,
    const engine::voxel::SurfaceAnchor& rightAnchor
) noexcept {
    return leftAnchor.hostingPlanetCellIndex == rightAnchor.hostingPlanetCellIndex &&
           leftAnchor.anchorDirection.coordinateX == rightAnchor.anchorDirection.coordinateX &&
           leftAnchor.anchorDirection.coordinateY == rightAnchor.anchorDirection.coordinateY &&
           leftAnchor.anchorDirection.coordinateZ == rightAnchor.anchorDirection.coordinateZ;
}

bool dispatchSubmitAndHarvestProbe(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& targetResources,
    render::simulation::SurfaceRegionPersistenceState& targetPersistence,
    engine::world::SimulationWorldState& targetWorld,
    double stepDeltaSeconds,
    const glm::vec3& probeRayOriginMeters,
    const glm::vec3& probeRayDirectionUnit,
    bool& outIncludedProbe
) {
    outIncludedProbe = false;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    render::simulation::dispatchFrameSimulation(
        commandBuffer,
        targetResources,
        targetPersistence,
        targetWorld,
        stepDeltaSeconds,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        false
    );
    outIncludedProbe = targetResources.lastDispatchedIncludedProbe;
    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    targetResources.activeRecordingCommandBuffer = nullptr;
    targetResources.lastDispatchedIncludedProbe = false;
    targetResources.recordedPlanetReadback.reset();
    if (submittedFence == nullptr) {
        return false;
    }
    if (outIncludedProbe) {
        const std::uint32_t probeSlot = targetResources.lastDispatchedProbeSlot;
        if (targetResources.probeFences[probeSlot] != nullptr) {
            SDL_ReleaseGPUFence(targetResources.gpuDevice, targetResources.probeFences[probeSlot]);
        }
        targetResources.probeFences[probeSlot] = submittedFence;
        targetResources.probeSequences[probeSlot] = targetResources.nextProbeSequence++;
    } else {
        SDL_WaitForGPUFences(targetResources.gpuDevice, true, &submittedFence, 1U);
        SDL_ReleaseGPUFence(targetResources.gpuDevice, submittedFence);
    }
    render::simulation::harvestCompletedProbeSlots(targetResources, targetWorld, true);
    return true;
}

bool prepareSteppedInteriorWorld(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& targetWorld,
    render::simulation::GpuSimulationResources& targetResources,
    render::simulation::SurfaceRegionPersistenceState& targetPersistence,
    std::vector<engine::gpu::GpuSurfaceCellState>& initialCellsOut
) {
    targetWorld = engine::world::createInitialSimulationWorld(42ULL);
    targetWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(targetWorld, 2.0);
    const auto shiftedAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        targetWorld.planetGrid, targetWorld.surfaceAnchor, 4.0, 0.0
    );
    if (shiftedAnchor.hostingPlanetCellIndex == targetWorld.surfaceAnchor.hostingPlanetCellIndex) {
        std::fprintf(stderr, "[test-gpu] #111 interior upload fixture did not cross a host boundary\n");
        return false;
    }
    targetWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(targetWorld, engine::camera::ViewMode::SurfaceVoxels);
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, targetWorld, targetResources)) {
        return false;
    }
    targetWorld.requiresGpuPlanetReset = false;
    targetWorld.requiresGpuSurfaceReset = false;
    targetResources.gpuPlanetCommittedElapsedSeconds = targetWorld.elapsedSimulationSeconds;
    targetResources.gpuPlanetCommittedStepCount = targetWorld.currentPlanetState.completedStepCount;
    render::simulation::resetSurfaceRegionPersistence(targetPersistence, targetWorld, true);

    if (!render::simulation::downloadActiveSurfaceStates(targetResources, initialCellsOut)) {
        return false;
    }
    const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float planetReferenceDepthMeters =
        static_cast<float>(targetWorld.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
        for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
            auto& surfaceCell = initialCellsOut[flatSurfaceIndex(0U, eastCell, northCell)];
            surfaceCell.bedrockElevationMeters = (eastCell >= 272U) ? 8.0f : 0.0f;
            surfaceCell.fluidDepthMeters = domain0ReferenceDepthMeters;
            surfaceCell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            surfaceCell.solidFraction = 1.0f;
        }
    }
    if (!render::simulation::uploadActiveSurfaceStatesBlocking(targetResources, initialCellsOut)) {
        return false;
    }
    for (double& mantleTemperatureDelta : targetWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
        mantleTemperatureDelta += 120.0;
    }
    targetWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 20.0f, 0.0f};
    return true;
}

} // namespace derivean::application::test::replay_contract
