#include "surface/reanchor/LiveReanchorEvolutionRollbackTests.hpp"
#include "surface/reanchor/LiveShiftRollbackFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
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
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyLiveReanchorEvolutionRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C5b: Unpaused live physics (dt = 0.016 s) during a deferred live shift must evolve the unshifted GPU
    // surface strictly on the committed old anchor (never the uncommitted new anchor), matching a reference
    // world that delays the same move until Frame 2 bit-for-bit across both frames and shift history.
    engine::world::SimulationWorldState referenceStepWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState deferredStepWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceStepWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(deferredStepWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationResources referenceStepResources{};
    render::simulation::GpuSimulationResources deferredStepResources{};
    if (!render::simulation::initializeGpuSimulationResources(
            graphicsDevice, referenceStepWorld, referenceStepResources
        ) ||
        !render::simulation::initializeGpuSimulationResources(
            graphicsDevice, deferredStepWorld, deferredStepResources
        )) {
        render::simulation::releaseGpuSimulationResources(referenceStepResources);
        render::simulation::releaseGpuSimulationResources(deferredStepResources);
        return false;
    }
    referenceStepWorld.requiresGpuPlanetReset = false;
    referenceStepWorld.requiresGpuSurfaceReset = false;
    deferredStepWorld.requiresGpuPlanetReset = false;
    deferredStepWorld.requiresGpuSurfaceReset = false;
    referenceStepResources.gpuPlanetCommittedElapsedSeconds = referenceStepWorld.elapsedSimulationSeconds;
    referenceStepResources.gpuPlanetCommittedStepCount = referenceStepWorld.currentPlanetState.completedStepCount;
    deferredStepResources.gpuPlanetCommittedElapsedSeconds = deferredStepWorld.elapsedSimulationSeconds;
    deferredStepResources.gpuPlanetCommittedStepCount = deferredStepWorld.currentPlanetState.completedStepCount;

    render::simulation::SurfaceRegionPersistenceState referenceStepPersistence{};
    render::simulation::SurfaceRegionPersistenceState deferredStepPersistence{};
    render::simulation::resetSurfaceRegionPersistence(referenceStepPersistence, referenceStepWorld, true);
    render::simulation::resetSurfaceRegionPersistence(deferredStepPersistence, deferredStepWorld, true);

    // Move deferredStepWorld by (+4 m East, +400 m North) so Coriolis latitude and solar zenith
    // differ measurably between the committed old anchor and uncommitted new anchor.
    engine::world::moveSurfaceCameraAndReanchor(deferredStepWorld, 4.0f, 400.0f, 0.0f);

    const glm::vec3 probeRayOriginMeters{0.0f, 20.0f, 0.0f};
    const glm::vec3 probeRayDirectionUnit{0.0f, -1.0f, 0.0f};
    const double frame1ReferenceDeltaSeconds =
        engine::world::consumeFrameSimulationDeltaSeconds(referenceStepWorld, 0.016);
    const double frame1DeferredDeltaSeconds =
        engine::world::consumeFrameSimulationDeltaSeconds(deferredStepWorld, 0.016);

    bool referenceFrame1IncludedProbe = false;
    bool deferredFrame1IncludedProbe = true;
    const bool referenceFrame1Dispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        referenceStepResources,
        referenceStepPersistence,
        referenceStepWorld,
        frame1ReferenceDeltaSeconds,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        referenceFrame1IncludedProbe
    );
    SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
        deferredStepResources.surfacePlanetPatchUploadBuffer;
    deferredStepResources.surfacePlanetPatchUploadBuffer = nullptr;
    const bool deferredFrame1Dispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        deferredStepResources,
        deferredStepPersistence,
        deferredStepWorld,
        frame1DeferredDeltaSeconds,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        deferredFrame1IncludedProbe
    );
    deferredStepResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

    std::vector<engine::gpu::GpuSurfaceCellState> referenceFrame1SurfaceCells;
    std::vector<engine::gpu::GpuSurfaceCellState> deferredFrame1SurfaceCells;
    const bool frame1MatchesReference =
        referenceFrame1Dispatched &&
        deferredFrame1Dispatched &&
        referenceFrame1IncludedProbe &&
        !deferredFrame1IncludedProbe &&
        deferredStepWorld.latestSurfaceProbeResult.probeAnchorGeneration !=
            deferredStepWorld.surfaceAnchorGeneration &&
        deferredStepPersistence.activeRegionHistory.appliedShifts.empty() &&
        render::simulation::downloadActiveSurfaceStates(referenceStepResources, referenceFrame1SurfaceCells) &&
        render::simulation::downloadActiveSurfaceStates(deferredStepResources, deferredFrame1SurfaceCells) &&
        std::memcmp(
            referenceFrame1SurfaceCells.data(),
            deferredFrame1SurfaceCells.data(),
            referenceFrame1SurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;
    if (!frame1MatchesReference) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move unpaused frame 1): deferred surface diverged or published new-anchor probe!\n"
        );
        render::simulation::releaseGpuSimulationResources(referenceStepResources);
        render::simulation::releaseGpuSimulationResources(deferredStepResources);
        return false;
    }

    // Frame 2: reference performs the exact same move now, while deferred retries with restored staging buffer.
    engine::world::moveSurfaceCameraAndReanchor(referenceStepWorld, 4.0f, 400.0f, 0.0f);
    const double frame2ReferenceDeltaSeconds =
        engine::world::consumeFrameSimulationDeltaSeconds(referenceStepWorld, 0.016);
    const double frame2DeferredDeltaSeconds =
        engine::world::consumeFrameSimulationDeltaSeconds(deferredStepWorld, 0.016);

    bool referenceFrame2IncludedProbe = false;
    bool deferredFrame2IncludedProbe = false;
    const bool referenceFrame2Dispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        referenceStepResources,
        referenceStepPersistence,
        referenceStepWorld,
        frame2ReferenceDeltaSeconds,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        referenceFrame2IncludedProbe
    );
    const bool deferredFrame2Dispatched = dispatchSubmitAndHarvestProbe(
            graphicsDevice,
        deferredStepResources,
        deferredStepPersistence,
        deferredStepWorld,
        frame2DeferredDeltaSeconds,
        probeRayOriginMeters,
        probeRayDirectionUnit,
        deferredFrame2IncludedProbe
    );

    std::vector<engine::gpu::GpuSurfaceCellState> referenceFrame2SurfaceCells;
    std::vector<engine::gpu::GpuSurfaceCellState> deferredFrame2SurfaceCells;
    const bool frame2MatchesReference =
        referenceFrame2Dispatched &&
        deferredFrame2Dispatched &&
        referenceFrame2IncludedProbe &&
        deferredFrame2IncludedProbe &&
        std::abs(deferredStepWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
        std::abs(deferredStepWorld.pendingGpuShiftNorthMeters) < 1.0e-9 &&
        deferredStepPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
        referenceStepPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
        deferredStepPersistence.activeRegionHistory.appliedShifts[0U].eventIndex == 1ULL &&
        referenceStepPersistence.activeRegionHistory.appliedShifts[0U].eventIndex == 1ULL &&
        deferredStepWorld.latestSurfaceProbeResult.probeAnchorGeneration ==
            deferredStepWorld.surfaceAnchorGeneration &&
        render::simulation::downloadActiveSurfaceStates(referenceStepResources, referenceFrame2SurfaceCells) &&
        render::simulation::downloadActiveSurfaceStates(deferredStepResources, deferredFrame2SurfaceCells) &&
        std::memcmp(
            referenceFrame2SurfaceCells.data(),
            deferredFrame2SurfaceCells.data(),
            referenceFrame2SurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;
    render::simulation::releaseGpuSimulationResources(referenceStepResources);
    render::simulation::releaseGpuSimulationResources(deferredStepResources);
    if (!frame2MatchesReference) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 live-move unpaused frame 2): retried surface or history diverged from reference!\n"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
