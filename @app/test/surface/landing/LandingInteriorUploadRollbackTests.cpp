#include "surface/landing/LandingInteriorUploadRollbackTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "SurfaceHostBoundaryFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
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

bool verifyLandingInteriorUploadRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C3 (#111 P2 review repro): A nearby landing across a host boundary must roll back cleanly when
    // surfaceAnchorInteriorUploadBuffer is unavailable (preserving departing 32-byte GPU interior column,
    // anchor, generation, and pending transition), then commit the +120 K target interior column on retry.
    engine::world::SimulationWorldState pathCWorld = engine::world::createInitialSimulationWorld(42ULL);
    pathCWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(pathCWorld, 40.0);
    pathCWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(pathCWorld, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationResources pathCResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, pathCWorld, pathCResources)) {
        return false;
    }
    pathCResources.gpuPlanetCommittedElapsedSeconds = pathCWorld.elapsedSimulationSeconds;
    pathCResources.gpuPlanetCommittedStepCount = pathCWorld.currentPlanetState.completedStepCount;
    render::simulation::SurfaceRegionPersistenceState pathCPersistence{};
    render::simulation::resetSurfaceRegionPersistence(pathCPersistence, pathCWorld, true);

    render::simulation::SurfaceAnchorInteriorColumn departingColumn{};
    if (!render::simulation::downloadBufferBlocking(
            pathCResources.gpuDevice,
            render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
            pathCResources.surfaceAnchorInteriorDownloadBuffer,
            &departingColumn,
            static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
        )) {
        render::simulation::releaseGpuSimulationResources(pathCResources);
        return false;
    }

    // Inject +120 K mantle temperature anomaly into the host planet snapshot so target != departing column.
    for (double& mantleDelta : pathCWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
        mantleDelta += 120.0;
    }
    const auto initialAnchor = pathCWorld.surfaceAnchor;
    const std::uint64_t initialGeneration = pathCWorld.surfaceAnchorGeneration;
    const std::uint32_t initialBufferIndex = pathCResources.activeSurfaceBufferIndex;
    const auto targetAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        pathCWorld.planetGrid, pathCWorld.surfaceAnchor, 80.0, 0.0
    );
    if (targetAnchor.hostingPlanetCellIndex == initialAnchor.hostingPlanetCellIndex) {
        std::fprintf(stderr, "[test-gpu] #111 Path C upload fixture did not cross a host boundary\n");
        render::simulation::releaseGpuSimulationResources(pathCResources);
        return false;
    }
    const render::simulation::SurfaceAnchorInteriorColumn expectedTargetColumn =
        render::simulation::sampleAuthoritativeHostInteriorColumn(pathCWorld, targetAnchor);

    engine::world::landAtPlanetDirection(pathCWorld, targetAnchor.anchorDirection);
    SDL_GPUTransferBuffer* savedInteriorUpload = pathCResources.surfaceAnchorInteriorUploadBuffer;
    pathCResources.surfaceAnchorInteriorUploadBuffer = nullptr;
    render::simulation::preparePendingSurfaceTransition(pathCResources, pathCPersistence, pathCWorld);
    pathCResources.surfaceAnchorInteriorUploadBuffer = savedInteriorUpload;

    render::simulation::SurfaceAnchorInteriorColumn afterFailureColumn{};
    const bool downloadedAfterFailure = render::simulation::downloadBufferBlocking(
        pathCResources.gpuDevice,
        render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
        pathCResources.surfaceAnchorInteriorDownloadBuffer,
        &afterFailureColumn,
        static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
    );
    if (!downloadedAfterFailure ||
        !pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ||
        pathCWorld.surfaceAnchorGeneration != initialGeneration ||
        pathCWorld.surfaceAnchor.hostingPlanetCellIndex != initialAnchor.hostingPlanetCellIndex ||
        pathCResources.activeSurfaceBufferIndex != initialBufferIndex ||
        pathCWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
        std::memcmp(&afterFailureColumn, &departingColumn, sizeof(departingColumn)) != 0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 Path C interior upload rollback): pending=%d gen=%llu view=%d\n",
            pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
            static_cast<unsigned long long>(pathCWorld.surfaceAnchorGeneration),
            static_cast<int>(pathCWorld.activeViewMode)
        );
        render::simulation::releaseGpuSimulationResources(pathCResources);
        return false;
    }

    // Retry with restored upload buffer: must commit landing and update GPU interior column to +120 K target.
    render::simulation::preparePendingSurfaceTransition(pathCResources, pathCPersistence, pathCWorld);
    render::simulation::SurfaceAnchorInteriorColumn afterRetryColumn{};
    const bool downloadedAfterRetry = render::simulation::downloadBufferBlocking(
        pathCResources.gpuDevice,
        render::simulation::activeSurfaceAnchorInteriorBuffer(pathCResources),
        pathCResources.surfaceAnchorInteriorDownloadBuffer,
        &afterRetryColumn,
        static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceAnchorInteriorColumn))
    );
    render::simulation::releaseGpuSimulationResources(pathCResources);

    const double retryAnomaly =
        static_cast<double>(afterRetryColumn.mantleTemperatureDeltaHigh) +
        static_cast<double>(afterRetryColumn.mantleTemperatureDeltaLow);
    const double expectedAnomaly =
        static_cast<double>(expectedTargetColumn.mantleTemperatureDeltaHigh) +
        static_cast<double>(expectedTargetColumn.mantleTemperatureDeltaLow);
    if (!downloadedAfterRetry ||
        pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ||
        pathCWorld.surfaceAnchorGeneration != initialGeneration + 1ULL ||
        pathCWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        std::memcmp(&afterRetryColumn, &expectedTargetColumn, sizeof(expectedTargetColumn)) != 0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 Path C interior upload retry): pending=%d gen=%llu anomaly=%.6f (exp %.6f)\n",
            pathCWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
            static_cast<unsigned long long>(pathCWorld.surfaceAnchorGeneration),
            retryAnomaly,
            expectedAnomaly
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
