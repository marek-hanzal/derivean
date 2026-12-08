#include "clock/replay/BudgetedReplayScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyUninitializedLandingRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C1: Path A & Path B failure via real landAtPlanetDirection.
    engine::world::SimulationWorldState failWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(failWorld, engine::camera::ViewMode::OrbitalGlobe);
    const auto startAnchor = failWorld.surfaceAnchor;
    const auto targetDir = derivean::simulation::math::scaleVector(startAnchor.anchorDirection, -1.0);
    const auto targetAnchor = engine::voxel::buildSurfaceAnchorAtDirection(failWorld.planetGrid, targetDir);

    render::simulation::GpuSimulationResources brokenResources{};
    brokenResources.gpuDevice = graphicsDevice.deviceHandle();
    brokenResources.gpuPlanetCommittedElapsedSeconds = failWorld.lastSyncedPlanetTimeSeconds;
    brokenResources.gpuPlanetCommittedStepCount = failWorld.currentPlanetState.completedStepCount;

    // Path A failure (null surfaceUploadStagingBuffer / surfaceCellStateBuffers).
    {
        render::simulation::SurfaceRegionPersistenceState persistence{};
        render::simulation::resetSurfaceRegionPersistence(persistence, failWorld, true);
        render::simulation::appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            render::simulation::CommittedSimulationEvent{0.0, 0.016, false}
        );
        render::simulation::CachedSurfaceRegion cachedTarget{};
        cachedTarget.surfaceAnchor = targetAnchor;
        cachedTarget.savedCompletedStepCount = 0ULL;
        cachedTarget.surfaceCellStates.resize(engine::gpu::gpuSurfaceTotalCellCount);
        persistence.surfaceRegionCache.push_back(std::move(cachedTarget));

        failWorld.surfaceAnchor = startAnchor;
        failWorld.surfaceAnchorGeneration = 7ULL;
        failWorld.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
        engine::world::landAtPlanetDirection(failWorld, targetDir);
        render::simulation::preparePendingSurfaceTransition(brokenResources, persistence, failWorld);
        if (!failWorld.pendingSurfaceTransition.pendingRegionSwitch ||
            failWorld.surfaceAnchorGeneration != 7ULL ||
            failWorld.surfaceAnchor.hostingPlanetCellIndex != startAnchor.hostingPlanetCellIndex ||
            persistence.replayState.isActive) {
            std::fprintf(stderr, "[test-gpu] FAILED (#111 Path A): failed upload corrupted anchor/transition/replay!\n");
            return false;
        }
    }

    // Path B failure (evicted history present, GPU initialize pipeline null).
    {
        render::simulation::SurfaceRegionPersistenceState persistence{};
        render::simulation::resetSurfaceRegionPersistence(persistence, failWorld, true);
        render::simulation::appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            render::simulation::CommittedSimulationEvent{0.0, 0.016, false}
        );
        render::simulation::VisitedSurfaceRegionHistory evictedHistory = persistence.activeRegionHistory;
        evictedHistory.creationAnchor = targetAnchor;
        evictedHistory.currentAnchor = targetAnchor;
        evictedHistory.creationEventIndex = 0ULL;
        persistence.visitedRegionHistories.push_back(evictedHistory);

        failWorld.surfaceAnchor = startAnchor;
        failWorld.surfaceAnchorGeneration = 11ULL;
        failWorld.pendingSurfaceTransition = engine::world::SurfaceLandingTransition{};
        engine::world::landAtPlanetDirection(failWorld, targetDir);
        render::simulation::preparePendingSurfaceTransition(brokenResources, persistence, failWorld);
        if (!failWorld.pendingSurfaceTransition.pendingRegionSwitch ||
            failWorld.surfaceAnchorGeneration != 11ULL ||
            failWorld.surfaceAnchor.hostingPlanetCellIndex != startAnchor.hostingPlanetCellIndex ||
            persistence.replayState.isActive) {
            std::fprintf(stderr, "[test-gpu] FAILED (#111 Path B): failed GPU init corrupted anchor/transition/replay!\n");
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
