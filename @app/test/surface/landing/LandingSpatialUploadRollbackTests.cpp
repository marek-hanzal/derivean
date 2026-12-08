// One nearby landing compares a mandatory spatial upload failure and a clean retry against every committed GPU resource (304 lines).
#include "surface/landing/LandingSpatialUploadRollbackTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "SurfaceHostBoundaryFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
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

bool verifyLandingSpatialUploadRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C4 (#111 P2 review repro): A nearby landing across a host boundary (+120 K mantle) must roll back
    // the entire transaction when the mandatory 48-triangle Delaunay spatial patch upload fails
    // (surfacePlanetPatchUploadBuffer unavailable while surfaceAnchorInteriorUploadBuffer stays valid),
    // preserving departing Domain 3 GPU hash, full surface VRAM, anchor, generation, boundary ledger, interior
    // column, and pending landing request, then matching a clean reference run bit-for-bit after retry.
    auto computeDomain3StateHash = [](const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates) noexcept {
        const std::size_t domain3Offset =
            3U * static_cast<std::size_t>(engine::gpu::gpuSurfaceCellsPerDomain);
        const auto* bytePointer =
            reinterpret_cast<const std::uint8_t*>(surfaceStates.data() + domain3Offset);
        const std::size_t byteCount =
            static_cast<std::size_t>(engine::gpu::gpuSurfaceCellsPerDomain) *
            sizeof(engine::gpu::GpuSurfaceCellState);
        std::uint64_t hashValue = 14695981039346656037ULL;
        for (std::size_t byteIndex = 0U; byteIndex < byteCount; ++byteIndex) {
            hashValue ^= static_cast<std::uint64_t>(bytePointer[byteIndex]);
            hashValue *= 1099511628211ULL;
        }
        return hashValue;
    };

    auto anchorsMatchExactly = [](const engine::voxel::SurfaceAnchor& leftAnchor,
                                  const engine::voxel::SurfaceAnchor& rightAnchor) noexcept {
        return leftAnchor.hostingPlanetCellIndex == rightAnchor.hostingPlanetCellIndex &&
               leftAnchor.anchorDirection.coordinateX == rightAnchor.anchorDirection.coordinateX &&
               leftAnchor.anchorDirection.coordinateY == rightAnchor.anchorDirection.coordinateY &&
               leftAnchor.anchorDirection.coordinateZ == rightAnchor.anchorDirection.coordinateZ;
    };

    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState patchFailureWorld = engine::world::createInitialSimulationWorld(42ULL);
    referenceWorld.surfaceAnchor = anchorBeforeEastwardHostBoundary(referenceWorld, 40.0);
    patchFailureWorld.surfaceAnchor = referenceWorld.surfaceAnchor;
    referenceWorld.isSimulationPaused = true;
    patchFailureWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::switchActiveViewMode(patchFailureWorld, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationResources referenceResources{};
    render::simulation::GpuSimulationResources patchFailureResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, referenceWorld, referenceResources) ||
        !render::simulation::initializeGpuSimulationResources(graphicsDevice, patchFailureWorld, patchFailureResources)) {
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }
    referenceResources.gpuPlanetCommittedElapsedSeconds = referenceWorld.elapsedSimulationSeconds;
    referenceResources.gpuPlanetCommittedStepCount = referenceWorld.currentPlanetState.completedStepCount;
    patchFailureResources.gpuPlanetCommittedElapsedSeconds = patchFailureWorld.elapsedSimulationSeconds;
    patchFailureResources.gpuPlanetCommittedStepCount = patchFailureWorld.currentPlanetState.completedStepCount;

    render::simulation::SurfaceRegionPersistenceState referencePersistence{};
    render::simulation::SurfaceRegionPersistenceState patchFailurePersistence{};
    render::simulation::resetSurfaceRegionPersistence(referencePersistence, referenceWorld, true);
    render::simulation::resetSurfaceRegionPersistence(patchFailurePersistence, patchFailureWorld, true);

    for (double& mantleTemperatureDelta : referenceWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
        mantleTemperatureDelta += 120.0;
    }
    for (double& mantleTemperatureDelta : patchFailureWorld.currentPlanetState.mantleTemperatureDeltaKelvin) {
        mantleTemperatureDelta += 120.0;
    }

    const auto initialAnchor = patchFailureWorld.surfaceAnchor;
    const std::uint64_t initialGeneration = patchFailureWorld.surfaceAnchorGeneration;
    const std::uint32_t initialBufferIndex = patchFailureResources.activeSurfaceBufferIndex;
    const auto initialRemainderEastMeters = patchFailureResources.domainShiftRemainderEastMeters;
    const auto initialRemainderNorthMeters = patchFailureResources.domainShiftRemainderNorthMeters;
    const std::size_t initialAppliedShiftCount = patchFailurePersistence.activeRegionHistory.appliedShifts.size();
    const bool initialHasDepartureBoundaryLedger =
        patchFailurePersistence.activeRegionHistory.hasDepartureBoundaryLedger;

    const auto targetAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        patchFailureWorld.planetGrid, patchFailureWorld.surfaceAnchor, 80.0, 0.0
    );
    const engine::gpu::SurfacePlanetSpatialPatch expectedSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatch(
            patchFailureWorld.planetGrid,
            patchFailureWorld.planetConfiguration,
            patchFailureWorld.currentPlanetState,
            targetAnchor
        );
    if (!expectedSpatialPatch.hasSpatialSamples || expectedSpatialPatch.triangleCount != 48U) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 Path C spatial patch): expected 48 triangles, got %u (hasSamples=%d)\n",
            expectedSpatialPatch.triangleCount,
            expectedSpatialPatch.hasSpatialSamples ? 1 : 0
        );
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> departingSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        departingBoundaryLedger{};
    render::simulation::SurfaceAnchorInteriorColumn departingInteriorColumn{};
    if (!render::simulation::downloadActiveSurfaceAndLedger(
            patchFailureResources,
            departingSurfaceStates,
            departingBoundaryLedger,
            departingInteriorColumn
        )) {
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }
    const std::uint64_t departingDomain3Hash = computeDomain3StateHash(departingSurfaceStates);

    // Clean reference Path C run without fault injection.
    engine::world::landAtPlanetDirection(referenceWorld, targetAnchor.anchorDirection);
    render::simulation::preparePendingSurfaceTransition(
        referenceResources, referencePersistence, referenceWorld
    );
    std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        referenceBoundaryLedger{};
    render::simulation::SurfaceAnchorInteriorColumn referenceInteriorColumn{};
    if (referenceWorld.pendingSurfaceTransition.pendingRegionSwitch ||
        referenceWorld.surfaceAnchorGeneration != initialGeneration + 1ULL ||
        referenceWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        !render::simulation::downloadActiveSurfaceAndLedger(
            referenceResources,
            referenceSurfaceStates,
            referenceBoundaryLedger,
            referenceInteriorColumn
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#111 P2 Path C spatial patch): clean reference landing failed!\n");
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }
    const std::uint64_t referenceDomain3Hash = computeDomain3StateHash(referenceSurfaceStates);
    if (referenceDomain3Hash == departingDomain3Hash ||
        std::memcmp(&referenceInteriorColumn, &departingInteriorColumn, sizeof(referenceInteriorColumn)) == 0) {
        std::fprintf(stderr,
            "[test-gpu] FAILED (#111 P2 Path C spatial patch): reference did not update Domain 3 and interior\n");
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }

    // Fault-injected Path C run: hide ONLY surfacePlanetPatchUploadBuffer for the 48-triangle patch upload.
    engine::world::landAtPlanetDirection(patchFailureWorld, targetAnchor.anchorDirection);
    SDL_GPUTransferBuffer* savedSpatialPatchUploadBuffer =
        patchFailureResources.surfacePlanetPatchUploadBuffer;
    patchFailureResources.surfacePlanetPatchUploadBuffer = nullptr;
    render::simulation::preparePendingSurfaceTransition(
        patchFailureResources, patchFailurePersistence, patchFailureWorld
    );
    patchFailureResources.surfacePlanetPatchUploadBuffer = savedSpatialPatchUploadBuffer;

    std::vector<engine::gpu::GpuSurfaceCellState> afterFailureSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterFailureBoundaryLedger{};
    render::simulation::SurfaceAnchorInteriorColumn afterFailureInteriorColumn{};
    const bool downloadedAfterFailure = render::simulation::downloadActiveSurfaceAndLedger(
        patchFailureResources,
        afterFailureSurfaceStates,
        afterFailureBoundaryLedger,
        afterFailureInteriorColumn
    );
    const std::uint64_t afterFailureDomain3Hash =
        downloadedAfterFailure ? computeDomain3StateHash(afterFailureSurfaceStates) : 0ULL;
    if (!downloadedAfterFailure ||
        !patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ||
        !anchorsMatchExactly(patchFailureWorld.surfaceAnchor, initialAnchor) ||
        patchFailureWorld.surfaceAnchorGeneration != initialGeneration ||
        patchFailureWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
        patchFailureResources.activeSurfaceBufferIndex != initialBufferIndex ||
        patchFailureResources.domainShiftRemainderEastMeters != initialRemainderEastMeters ||
        patchFailureResources.domainShiftRemainderNorthMeters != initialRemainderNorthMeters ||
        patchFailurePersistence.activeRegionHistory.appliedShifts.size() != initialAppliedShiftCount ||
        patchFailurePersistence.activeRegionHistory.hasDepartureBoundaryLedger != initialHasDepartureBoundaryLedger ||
        patchFailurePersistence.replayState.isActive ||
        afterFailureDomain3Hash != departingDomain3Hash ||
        std::memcmp(
            afterFailureSurfaceStates.data(),
            departingSurfaceStates.data(),
            departingSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0 ||
        std::memcmp(
            afterFailureBoundaryLedger.data(),
            departingBoundaryLedger.data(),
            sizeof(departingBoundaryLedger)
        ) != 0 ||
        std::memcmp(
            &afterFailureInteriorColumn,
            &departingInteriorColumn,
            sizeof(departingInteriorColumn)
        ) != 0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 Path C spatial patch rollback): pending=%d gen=%llu (exp %llu) D3=%016llx (exp %016llx)\n",
            patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
            static_cast<unsigned long long>(patchFailureWorld.surfaceAnchorGeneration),
            static_cast<unsigned long long>(initialGeneration),
            static_cast<unsigned long long>(afterFailureDomain3Hash),
            static_cast<unsigned long long>(departingDomain3Hash)
        );
        render::simulation::releaseGpuSimulationResources(referenceResources);
        render::simulation::releaseGpuSimulationResources(patchFailureResources);
        return false;
    }

    // Retry Path C with restored spatial patch upload buffer: must match clean reference bit-for-bit.
    render::simulation::preparePendingSurfaceTransition(
        patchFailureResources, patchFailurePersistence, patchFailureWorld
    );
    std::vector<engine::gpu::GpuSurfaceCellState> afterRetrySurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterRetryBoundaryLedger{};
    render::simulation::SurfaceAnchorInteriorColumn afterRetryInteriorColumn{};
    const bool downloadedAfterRetry = render::simulation::downloadActiveSurfaceAndLedger(
        patchFailureResources,
        afterRetrySurfaceStates,
        afterRetryBoundaryLedger,
        afterRetryInteriorColumn
    );
    const std::uint64_t afterRetryDomain3Hash =
        downloadedAfterRetry ? computeDomain3StateHash(afterRetrySurfaceStates) : 0ULL;
    const bool retryMatchesReference =
        downloadedAfterRetry &&
        !patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch &&
        patchFailureWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        anchorsMatchExactly(patchFailureWorld.surfaceAnchor, referenceWorld.surfaceAnchor) &&
        patchFailureWorld.surfaceAnchorGeneration == referenceWorld.surfaceAnchorGeneration &&
        patchFailureResources.domainShiftRemainderEastMeters == referenceResources.domainShiftRemainderEastMeters &&
        patchFailureResources.domainShiftRemainderNorthMeters == referenceResources.domainShiftRemainderNorthMeters &&
        afterRetryDomain3Hash == referenceDomain3Hash &&
        std::memcmp(
            afterRetrySurfaceStates.data(),
            referenceSurfaceStates.data(),
            referenceSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0 &&
        std::memcmp(
            afterRetryBoundaryLedger.data(),
            referenceBoundaryLedger.data(),
            sizeof(referenceBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            &afterRetryInteriorColumn,
            &referenceInteriorColumn,
            sizeof(referenceInteriorColumn)
        ) == 0;
    render::simulation::releaseGpuSimulationResources(referenceResources);
    render::simulation::releaseGpuSimulationResources(patchFailureResources);
    if (!retryMatchesReference) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 P2 Path C spatial patch retry): pending=%d gen=%llu (exp %llu) D3=%016llx (exp %016llx)\n",
            patchFailureWorld.pendingSurfaceTransition.pendingRegionSwitch ? 1 : 0,
            static_cast<unsigned long long>(patchFailureWorld.surfaceAnchorGeneration),
            static_cast<unsigned long long>(referenceWorld.surfaceAnchorGeneration),
            static_cast<unsigned long long>(afterRetryDomain3Hash),
            static_cast<unsigned long long>(referenceDomain3Hash)
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
