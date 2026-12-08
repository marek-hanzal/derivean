#include "surface/reanchor/PausedReanchorProbeRollbackTests.hpp"
#include "surface/reanchor/LiveShiftRollbackFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyPausedReanchorProbeRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C5a: Paused seed-42 solid 8.0 m D0 step with normal +4.0 m East player movement reanchor.
    engine::world::SimulationWorldState liveMoveWorld = engine::world::createInitialSimulationWorld(42ULL);
    liveMoveWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(liveMoveWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationResources liveMoveResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, liveMoveWorld, liveMoveResources)) {
        return false;
    }
    liveMoveWorld.requiresGpuPlanetReset = false;
    liveMoveWorld.requiresGpuSurfaceReset = false;
    liveMoveResources.gpuPlanetCommittedElapsedSeconds = liveMoveWorld.elapsedSimulationSeconds;
    liveMoveResources.gpuPlanetCommittedStepCount = liveMoveWorld.currentPlanetState.completedStepCount;
    render::simulation::SurfaceRegionPersistenceState liveMovePersistence{};
    render::simulation::resetSurfaceRegionPersistence(liveMovePersistence, liveMoveWorld, true);

    std::vector<engine::gpu::GpuSurfaceCellState> stepSurfaceCells;
    if (!render::simulation::downloadActiveSurfaceStates(liveMoveResources, stepSurfaceCells)) {
        render::simulation::releaseGpuSimulationResources(liveMoveResources);
        return false;
    }
    const float domain0ReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float planetReferenceDepthMeters =
        static_cast<float>(liveMoveWorld.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t northCell = 0U; northCell < engine::gpu::gpuSurfaceDomainDimension; ++northCell) {
        for (std::uint32_t eastCell = 0U; eastCell < engine::gpu::gpuSurfaceDomainDimension; ++eastCell) {
            auto& surfaceCell = stepSurfaceCells[flatSurfaceIndex(0U, eastCell, northCell)];
            // Step rises from 0.0 m at E = 0 m (eastCell = 256) to 8.0 m for E >= +2.0 m (eastCell >= 272),
            // placing +4.0 m East (eastCell = 288) solidly on the 8.0 m plateau.
            surfaceCell.bedrockElevationMeters = (eastCell >= 272U) ? 8.0f : 0.0f;
            surfaceCell.fluidDepthMeters = domain0ReferenceDepthMeters;
            surfaceCell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            surfaceCell.solidFraction = 1.0f;
        }
    }
    if (!render::simulation::uploadActiveSurfaceStatesBlocking(liveMoveResources, stepSurfaceCells)) {
        render::simulation::releaseGpuSimulationResources(liveMoveResources);
        return false;
    }

    liveMoveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 20.0f, 0.0f};
    const glm::vec3 probeRayOriginMeters{0.0f, 20.0f, 0.0f};
    const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};

    // Baseline frame at anchor generation 1: both foot height and straight-down ray hit must be 0.0 m.
    bool baselineIncludedProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            liveMoveResources,
            liveMovePersistence,
            liveMoveWorld,
            0.0,
            probeRayOriginMeters,
            probeRayDirectionUnit,
            baselineIncludedProbe
        ) ||
        !baselineIncludedProbe ||
        !liveMoveWorld.latestSurfaceProbeResult.hasRayMetadata ||
        liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 1ULL ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters) > 1.0e-4f ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters) > 1.0e-4f ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move baseline): included=%d gen=%llu foot=%.4f hit=%.4f\n",
            baselineIncludedProbe ? 1 : 0,
            static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
            liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters
        );
        render::simulation::releaseGpuSimulationResources(liveMoveResources);
        return false;
    }

    const auto initialAnchor = liveMoveWorld.surfaceAnchor;
    const std::uint32_t initialBufferIndex = liveMoveResources.activeSurfaceBufferIndex;

    // Normal player movement +4.0 m East triggers reanchor (generation 1 -> 2, pending shift +4.0 m).
    engine::world::moveSurfaceCameraAndReanchor(liveMoveWorld, 4.0f, 0.0f, 0.0f);
    if (liveMoveWorld.surfaceAnchorGeneration != 2ULL ||
        std::abs(liveMoveWorld.pendingGpuShiftEastMeters - 4.0) > 1.0e-9 ||
        std::abs(liveMoveWorld.cameraState.surfacePositionMeters.x) > 1.0e-5f ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters - (-4.0f)) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move reanchor): gen=%llu pendingEast=%.4f patchCenterEast=%.4f\n",
            static_cast<unsigned long long>(liveMoveWorld.surfaceAnchorGeneration),
            liveMoveWorld.pendingGpuShiftEastMeters,
            liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters
        );
        render::simulation::releaseGpuSimulationResources(liveMoveResources);
        return false;
    }

    // Frame 1 fault injection: hide ONLY surfacePlanetPatchUploadBuffer during the live shift attempt.
    SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
        liveMoveResources.surfacePlanetPatchUploadBuffer;
    liveMoveResources.surfacePlanetPatchUploadBuffer = nullptr;
    bool failedFrameIncludedProbe = true;
    const bool failedFrameDispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        liveMoveResources,
        liveMovePersistence,
        liveMoveWorld,
        0.0,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        failedFrameIncludedProbe
    );
    liveMoveResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

    std::vector<engine::gpu::GpuSurfaceCellState> afterFailureSurfaceCells;
    const bool downloadedAfterFailure =
        render::simulation::downloadActiveSurfaceStates(liveMoveResources, afterFailureSurfaceCells);
    if (!failedFrameDispatched ||
        failedFrameIncludedProbe ||
        !downloadedAfterFailure ||
        std::abs(liveMoveWorld.pendingGpuShiftEastMeters - 4.0) > 1.0e-9 ||
        liveMoveResources.activeSurfaceBufferIndex != initialBufferIndex ||
        !liveMovePersistence.activeRegionHistory.appliedShifts.empty() ||
        !anchorsMatchExactly(liveMovePersistence.activeRegionHistory.currentAnchor, initialAnchor) ||
        liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 1ULL ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters - (-4.0f)) > 1.0e-4f ||
        std::memcmp(
            afterFailureSurfaceCells.data(),
            stepSurfaceCells.data(),
            stepSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move deferred shift): includedProbe=%d pendingEast=%.4f probeGen=%llu patchCenterEast=%.4f shifts=%zu\n",
            failedFrameIncludedProbe ? 1 : 0,
            liveMoveWorld.pendingGpuShiftEastMeters,
            static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            liveMoveWorld.latestSurfaceProbeResult.patchCenterEastMeters,
            liveMovePersistence.activeRegionHistory.appliedShifts.size()
        );
        render::simulation::releaseGpuSimulationResources(liveMoveResources);
        return false;
    }

    // Frame 2 retry with restored staging buffer: shift must commit and publish exact 8.0 m for generation 2.
    bool retryFrameIncludedProbe = false;
    const bool retryFrameDispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        liveMoveResources,
        liveMovePersistence,
        liveMoveWorld,
        0.0,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        retryFrameIncludedProbe
    );
    render::simulation::releaseGpuSimulationResources(liveMoveResources);
    if (!retryFrameDispatched ||
        !retryFrameIncludedProbe ||
        std::abs(liveMoveWorld.pendingGpuShiftEastMeters) > 1.0e-9 ||
        liveMovePersistence.activeRegionHistory.appliedShifts.size() != 1U ||
        !anchorsMatchExactly(
            liveMovePersistence.activeRegionHistory.currentAnchor, liveMoveWorld.surfaceAnchor
        ) ||
        !liveMoveWorld.latestSurfaceProbeResult.hasRayMetadata ||
        liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration != 2ULL ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) > 1.0e-4f ||
        std::abs(liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters - 8.0f) > 1.0e-4f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move retry): includedProbe=%d pendingEast=%.4f probeGen=%llu foot=%.4f hit=%.4f shifts=%zu\n",
            retryFrameIncludedProbe ? 1 : 0,
            liveMoveWorld.pendingGpuShiftEastMeters,
            static_cast<unsigned long long>(liveMoveWorld.latestSurfaceProbeResult.probeAnchorGeneration),
            liveMoveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters,
            liveMoveWorld.latestSurfaceProbeResult.hitSurfaceHeightMeters,
            liveMovePersistence.activeRegionHistory.appliedShifts.size()
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
