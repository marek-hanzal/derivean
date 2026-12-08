// Cohesive GPU regression for the edit, live shift, and landing lifecycle (345 lines).
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "SurfaceEditAnchorTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

namespace gpuSimulation = render::simulation;

struct SurfaceEditAnchorFixture {
    gpuSimulation::GpuSimulationResources resources{};
    gpuSimulation::SurfaceRegionPersistenceState persistence{};

    ~SurfaceEditAnchorFixture() {
        gpuSimulation::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        gpuSimulation::releaseGpuSimulationResources(resources);
    }
};

bool verifySurfaceEditRejected(
    SurfaceEditAnchorFixture& fixture,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceLocalModification& edit,
    const char* stage
) {
    auto& resources = fixture.resources;
    auto& persistence = fixture.persistence;
    const auto captureJournalCounts = [&] {
        std::size_t visitedModificationCount = 0U;
        for (const auto& history : persistence.visitedRegionHistories) {
            visitedModificationCount += history.appliedModifications.size();
        }
        std::size_t persistentModificationCount = 0U;
        for (const auto& site : persistence.persistentModifiedSites) {
            persistentModificationCount += site.modifications.size();
        }
        return std::array{
            persistence.activeRegionHistory.appliedModifications.size(),
            visitedModificationCount,
            persistentModificationCount,
        };
    };

    std::vector<engine::gpu::GpuSurfaceCellState> surfaceBefore;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter;
    std::array<gpuSimulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledgerBefore{};
    std::array<gpuSimulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledgerAfter{};
    gpuSimulation::SurfaceAnchorInteriorColumn interiorBefore{};
    gpuSimulation::SurfaceAnchorInteriorColumn interiorAfter{};
    if (!gpuSimulation::downloadActiveSurfaceAndLedger(resources, surfaceBefore, ledgerBefore, interiorBefore)) {
        return false;
    }
    const auto nextIdentifierBefore = persistence.nextLocalModificationIdentifier;
    const auto journalCountsBefore = captureJournalCounts();
    const bool accepted = gpuSimulation::commitLocalSurfaceModification(resources, persistence, worldState, edit);
    if (!gpuSimulation::downloadActiveSurfaceAndLedger(resources, surfaceAfter, ledgerAfter, interiorAfter)) {
        return false;
    }
    const bool surfacePreserved = surfaceAfter.size() == surfaceBefore.size() &&
        std::memcmp(surfaceBefore.data(), surfaceAfter.data(), surfaceBefore.size() * sizeof(surfaceBefore.front())) == 0 &&
        std::memcmp(ledgerBefore.data(), ledgerAfter.data(), sizeof(ledgerBefore)) == 0 &&
        std::memcmp(&interiorBefore, &interiorAfter, sizeof(interiorBefore)) == 0;
    const bool journalPreserved = captureJournalCounts() == journalCountsBefore &&
        persistence.nextLocalModificationIdentifier == nextIdentifierBefore;
    const bool passed = !accepted && surfacePreserved && journalPreserved;
    std::fprintf(
        passed ? stdout : stderr, "[test-gpu] #318 %s: accepted=%d, surface preserved=%d, journal preserved=%d\n",
        stage, accepted, surfacePreserved, journalPreserved
    );
    return passed;
}

} // namespace

bool verifySurfaceEditUsesCommittedAnchor(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.surfacePositionMeters.x = 0.0f;
    worldState.cameraState.surfacePositionMeters.z = 0.0f;

    SurfaceEditAnchorFixture fixture;
    auto& resources = fixture.resources;
    auto& persistence = fixture.persistence;
    if (!gpuSimulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    gpuSimulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);

    const auto submitPausedFrame = [&] {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        gpuSimulation::dispatchFrameSimulation(
            commandBuffer, resources, persistence, worldState, 0.0,
            {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
        );
        auto* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        const bool completed = submittedFence != nullptr &&
            SDL_WaitForGPUFences(resources.gpuDevice, true, &submittedFence, 1U);
        gpuSimulation::trackSubmittedFence(resources, persistence, submittedFence, false, &worldState);
        gpuSimulation::harvestCompletedProbeSlots(resources, worldState, true);
        return completed;
    };

    constexpr double shiftMeters = 4.0;
    constexpr double spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[0];
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    constexpr auto shiftCellCount = static_cast<std::uint32_t>(shiftMeters / spacingMeters);
    constexpr auto edgeIndex = gpu::gpuSurfaceDomainDimension - 4U;
    constexpr double edgeEastMeters = (edgeIndex - centerIndex + 0.5) * spacingMeters;
    const auto bedrockAt = [](const std::vector<gpu::GpuSurfaceCellState>& cells, std::uint32_t eastIndex) {
        return cells[flatSurfaceIndex(0U, eastIndex, centerIndex)].bedrockElevationMeters;
    };
    const auto verifyElevation = [](const char* stage, float oldLocationDelta, float targetLocationDelta) {
        std::printf(
            "[test-gpu] #215 %s: old location %+.6f m, edit target %+.6f m\n",
            stage, oldLocationDelta, targetLocationDelta
        );
        return std::abs(oldLocationDelta) < 0.0001f && std::abs(targetLocationDelta - 2.0f) < 0.0001f;
    };

    std::vector<gpu::GpuSurfaceCellState> surfaceCells;
    if (!gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const float initialOldLocationBedrock = bedrockAt(surfaceCells, centerIndex);
    const float initialTargetLocationBedrock = bedrockAt(surfaceCells, centerIndex + shiftCellCount);
    const float initialEdgeBedrock = bedrockAt(surfaceCells, edgeIndex);
    const auto departingAnchor = worldState.surfaceAnchor;

    world::moveSurfaceCameraAndReanchor(worldState, static_cast<float>(shiftMeters), 0.0f, 0.0f);
    const auto targetDirection = worldState.surfaceAnchor.anchorDirection;
    voxel::SurfaceLocalModification centralEdit{};
    centralEdit.centerUnitDirection = targetDirection;
    centralEdit.radiusMeters = 1.0;
    centralEdit.bedrockElevationDeltaMeters = 2.0f;
    if (worldState.pendingGpuShiftEastMeters != shiftMeters ||
        !gpuSimulation::commitLocalSurfaceModification(resources, persistence, worldState, centralEdit) ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells) ||
        !verifyElevation(
            "before shift", bedrockAt(surfaceCells, centerIndex) - initialOldLocationBedrock,
            bedrockAt(surfaceCells, centerIndex + shiftCellCount) - initialTargetLocationBedrock
        )) {
        return false;
    }

    // A missing shift pipeline leaves the move queued and the departing surface resident.
    auto* shiftPipeline = resources.surfaceFluidShiftPipeline;
    resources.surfaceFluidShiftPipeline = nullptr;
    const bool submittedFailedShiftFrame = submitPausedFrame();
    resources.surfaceFluidShiftPipeline = shiftPipeline;
    if (!submittedFailedShiftFrame || worldState.pendingGpuShiftEastMeters != shiftMeters ||
        !persistence.activeRegionHistory.appliedShifts.empty()) {
        std::fprintf(
            stderr, "[test-gpu] #215 expected failed shift to stay queued (submitted=%d, pending=%+.3f m, shifts=%zu)\n",
            submittedFailedShiftFrame, worldState.pendingGpuShiftEastMeters,
            persistence.activeRegionHistory.appliedShifts.size()
        );
        return false;
    }

    // This footprint straddles the resident finest domain's edge and fits inside the requested domain.
    voxel::SurfaceLocalModification edgeEdit{};
    edgeEdit.centerUnitDirection = voxel::convertLocalOffsetToPlanetDirection(departingAnchor, edgeEastMeters, 0.0);
    edgeEdit.radiusMeters = 1.0;
    edgeEdit.bedrockElevationDeltaMeters = 3.0f;
    if (!gpuSimulation::commitLocalSurfaceModification(resources, persistence, worldState, edgeEdit) ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const float edgeDelta = bedrockAt(surfaceCells, edgeIndex) - initialEdgeBedrock;
    const auto& activeHistory = persistence.activeRegionHistory;
    if (std::abs(edgeDelta - 3.0f) >= 0.0001f ||
        activeHistory.appliedModifications.size() != 2U ||
        activeHistory.appliedModifications[0].appliedShiftCount != 0U ||
        activeHistory.appliedModifications[1].appliedShiftCount != 0U ||
        persistence.visitedRegionHistories.size() != 1U ||
        persistence.visitedRegionHistories.front().appliedModifications.size() != 2U ||
        persistence.persistentModifiedSites.size() != 2U ||
        persistence.persistentModifiedSites.back().domainMaterializationState[0] !=
            gpuSimulation::PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized ||
        persistence.persistentModifiedSites.back().materializedModificationCountPerDomain[0] != 1U) {
        std::fprintf(stderr, "[test-gpu] #215 failed shift edit: edge elevation change %+.6f m or journal mismatch\n", edgeDelta);
        return false;
    }
    std::printf("[test-gpu] #215 after failed shift: edge %+.6f m, partially materialized\n", edgeDelta);

    if (!submitPausedFrame() || worldState.pendingGpuShiftEastMeters != 0.0 ||
        activeHistory.appliedShifts.size() != 1U ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells) ||
        !verifyElevation(
            "after retry", bedrockAt(surfaceCells, centerIndex - shiftCellCount) - initialOldLocationBedrock,
            bedrockAt(surfaceCells, centerIndex) - initialTargetLocationBedrock
        )) {
        return false;
    }
    const float shiftedEdgeBedrock = bedrockAt(surfaceCells, edgeIndex - shiftCellCount);

    const auto land = [&](const auto& direction) {
        world::switchActiveViewMode(worldState, camera::ViewMode::OrbitalGlobe);
        world::landAtPlanetDirection(worldState, direction);
        gpuSimulation::preparePendingSurfaceTransition(resources, persistence, worldState);
    };
    const auto finishLanding = [&] {
        for (int frameIndex = 0; frameIndex < 16; ++frameIndex) {
            if (!submitPausedFrame()) {
                return false;
            }
            gpuSimulation::preparePendingSurfaceTransition(resources, persistence, worldState);
            if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels) {
                return true;
            }
        }
        return false;
    };

    land(simulation::math::scaleVector(targetDirection, -1.0));
    if (!finishLanding()) {
        std::fprintf(stderr, "[test-gpu] #215 departure landing did not finish\n");
        return false;
    }
    gpuSimulation::advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    // Drop the departing snapshot while retaining its journal to force the production replay path.
    persistence.surfaceRegionCache.clear();
    persistence.replayStepBudgetPerFrame = 1U;
    land(targetDirection);
    const double replayAnchorOffsetMeters = departingAnchor.planetRadiusMeters *
        simulation::math::computeVectorLength(
            simulation::math::subtractVectors(persistence.replayState.replayAnchor.anchorDirection, targetDirection)
        );
    if (!persistence.replayState.isActive || persistence.replayState.replayShifts.size() != 1U ||
        persistence.replayState.replayModifications.size() != 2U ||
        worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch ||
        std::abs(replayAnchorOffsetMeters - shiftMeters) >= 0.001) {
        std::fprintf(stderr, "[test-gpu] #215 expected replay of two edits followed by one shift\n");
        return false;
    }

    if (!verifySurfaceEditRejected(fixture, worldState, centralEdit, "active replay") || !finishLanding() ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const float replayEdgeDifference = bedrockAt(surfaceCells, edgeIndex - shiftCellCount) - shiftedEdgeBedrock;
    std::printf("[test-gpu] #215 replay edge difference from live %+.6f m\n", replayEdgeDifference);
    if (!verifyElevation(
            "after replay", bedrockAt(surfaceCells, centerIndex - shiftCellCount) - initialOldLocationBedrock,
            bedrockAt(surfaceCells, centerIndex) - initialTargetLocationBedrock
        ) || std::abs(replayEdgeDifference) >= 0.0001f) {
        return false;
    }

    // A landing between two nearby visits can select the remaining cached grid and a different journal.
    constexpr double nearbyAnchorOffsetMeters = 1.5;
    const auto replayedAnchor = worldState.surfaceAnchor;
    const auto nearbyDirection = voxel::convertLocalOffsetToPlanetDirection(replayedAnchor, nearbyAnchorOffsetMeters, 0.0);
    land(nearbyDirection);
    if (!finishLanding()) {
        return false;
    }
    const auto cachedAnchor = worldState.surfaceAnchor;
    land(simulation::math::scaleVector(targetDirection, -1.0));
    if (!finishLanding()) {
        return false;
    }
    gpuSimulation::advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    const auto chordDistanceMeters = [&](const auto& first, const auto& second) {
        return replayedAnchor.planetRadiusMeters *
            simulation::math::computeVectorLength(simulation::math::subtractVectors(first, second));
    };
    if (std::erase_if(persistence.surfaceRegionCache, [&](const auto& snapshot) {
            return chordDistanceMeters(snapshot.surfaceAnchor.anchorDirection, targetDirection) < 0.1;
        }) != 1U) {
        return false;
    }
    land(voxel::convertLocalOffsetToPlanetDirection(replayedAnchor, nearbyAnchorOffsetMeters * 0.5, 0.0));
    if (!finishLanding() || worldState.pendingGpuShiftEastMeters != 0.0 ||
        chordDistanceMeters(worldState.surfaceAnchor.anchorDirection, cachedAnchor.anchorDirection) >= 0.1 ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const float initialCachedBedrock = bedrockAt(surfaceCells, centerIndex);
    voxel::SurfaceLocalModification cachedEdit{};
    cachedEdit.centerUnitDirection = cachedAnchor.anchorDirection;
    cachedEdit.radiusMeters = 0.5;
    cachedEdit.bedrockElevationDeltaMeters = 2.0f;
    if (!gpuSimulation::commitLocalSurfaceModification(resources, persistence, worldState, cachedEdit) ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const double cachedJournalDistance = chordDistanceMeters(
        cachedAnchor.anchorDirection, persistence.activeRegionHistory.currentAnchor.anchorDirection
    );
    const float cachedEditDelta = bedrockAt(surfaceCells, centerIndex) - initialCachedBedrock;
    std::printf(
        "[test-gpu] #215 cache return: journal offset %.6f m, edit target %+.6f m\n",
        cachedJournalDistance, cachedEditDelta
    );
    if (std::abs(cachedEditDelta - 2.0f) >= 0.0001f) {
        return false;
    }

    // Inject the epoch mismatch left by a committed orbital warp, without changing the resident surface.
    world::switchActiveViewMode(worldState, camera::ViewMode::OrbitalGlobe);
    worldState.orbitalMacroEpoch = persistence.activeSurfaceBufferMacroEpoch + 1U;
    return verifySurfaceEditRejected(fixture, worldState, cachedEdit, "stale orbital epoch");
}

} // namespace derivean::application::test
