// Cohesive GPU regression fixtures for stale planetary readback during landing, live shifts, and surface edits (395 lines).
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "SurfaceReadbackRetryTests.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "readback/fn/PublishGpuSurfaceProbe.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <utility>
#include <vector>

namespace derivean::application::test {
namespace {

namespace renderer = render::simulation;
using engine::camera::ViewMode;
using engine::world::SimulationWorldState;
using render::device::GraphicsDevice;

constexpr double eastwardShiftMeters = 96.0;
constexpr double initialTemperatureKelvin = 2250.0;
constexpr double coolingDurationSeconds = 10.0 * 365.25 * 86'400.0;
constexpr std::uint32_t surfaceCenter = engine::gpu::gpuSurfaceDomainHalfDimension;

enum class SurfaceTransition { DistantLanding, NearbyLanding, WalkingShift };

struct SurfaceReadbackFixture {
    renderer::GpuSimulationResources resources{};
    renderer::SurfaceRegionPersistenceState persistence{};

    SurfaceReadbackFixture() = default;
    SurfaceReadbackFixture(const SurfaceReadbackFixture&) = delete;
    SurfaceReadbackFixture& operator=(const SurfaceReadbackFixture&) = delete;

    ~SurfaceReadbackFixture() {
        renderer::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        renderer::releaseGpuSimulationResources(resources);
    }
};

struct SurfaceSnapshot {
    std::vector<engine::gpu::GpuSurfaceCellState> cells;
    std::array<renderer::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledger{};
    renderer::SurfaceAnchorInteriorColumn interior{};
};

bool downloadSurface(const SurfaceReadbackFixture& fixture, SurfaceSnapshot& snapshot) {
    return renderer::downloadActiveSurfaceAndLedger(fixture.resources, snapshot.cells, snapshot.ledger, snapshot.interior);
}

bool preservesSurface(const SurfaceSnapshot& before, const SurfaceSnapshot& after) {
    return before.cells.size() == after.cells.size() &&
        std::memcmp(before.cells.data(), after.cells.data(), before.cells.size() * sizeof(before.cells.front())) == 0 &&
        std::memcmp(before.ledger.data(), after.ledger.data(), sizeof(before.ledger)) == 0 &&
        std::memcmp(&before.interior, &after.interior, sizeof(before.interior)) == 0;
}

bool submitFrame(
    SurfaceReadbackFixture& fixture,
    SimulationWorldState& worldState,
    bool coolPlanet,
    bool advanceOrbitalEpoch = false
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(fixture.resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!renderer::beginFrameSubmission(commandBuffer, fixture.resources, fixture.persistence, worldState)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer::trackSubmittedFence(fixture.resources, fixture.persistence, nullptr, false, &worldState);
        return false;
    }
    if (coolPlanet) {
        // Advance the authoritative GPU planet without publishing a host readback or changing the old local patch.
        const auto startClock = engine::world::readWorldSimulationClock(worldState);
        engine::world::advanceWorldSimulationClock(worldState, coolingDurationSeconds);
        ++worldState.completedSimulationSteps;
        if (advanceOrbitalEpoch) {
            ++worldState.orbitalMacroEpoch;
        }
        renderer::dispatchPlanetRadiativeCoolingPass(
            commandBuffer, fixture.resources, worldState, startClock, coolingDurationSeconds
        );
    } else {
        renderer::dispatchFrameSimulation(
            commandBuffer, fixture.resources, fixture.persistence, worldState, 0.0,
            {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
        );
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool submitted = fence != nullptr;
    renderer::trackSubmittedFence(fixture.resources, fixture.persistence, fence, false, &worldState);
    renderer::harvestCompletedProbeSlots(fixture.resources, worldState, true);
    return submitted;
}

bool prepareFixtureWithUnpublishedCooling(
    const GraphicsDevice& graphicsDevice,
    SurfaceReadbackFixture& fixture,
    SimulationWorldState& worldState,
    ViewMode viewMode,
    bool advanceOrbitalEpoch = false
) {
    auto& configuration = worldState.planetConfiguration;
    configuration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, viewMode);
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, fixture.resources) ||
        !renderer::publishAuthoritativeGpuOriginFootProbe(fixture.resources, worldState, false)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    renderer::resetSurfaceRegionPersistence(fixture.persistence, worldState, true, &fixture.resources);
    return submitFrame(fixture, worldState, true, advanceOrbitalEpoch) &&
        !renderer::hasCurrentPlanetSnapshot(fixture.resources, worldState);
}

bool verifySurfaceTransitionRetry(const GraphicsDevice& graphicsDevice, SurfaceTransition transition) {
    using namespace engine::world;
    using namespace simulation::math;
    const bool isDistantLanding = transition == SurfaceTransition::DistantLanding;
    const bool isWalkingShift = transition == SurfaceTransition::WalkingShift;
    const char* label = isWalkingShift ? "walking D3" : isDistantLanding ? "distant landing" : "nearby landing";

    auto worldState = createInitialSimulationWorld(42ULL);
    const auto& configuration = worldState.planetConfiguration;
    SurfaceReadbackFixture fixture;
    if (!prepareFixtureWithUnpublishedCooling(
            graphicsDevice, fixture, worldState, isWalkingShift ? ViewMode::SurfaceVoxels : ViewMode::OrbitalGlobe,
            isDistantLanding
        )) {
        std::fprintf(stderr, "[test-gpu] FAILED (#156 %s setup): expected a stale host snapshot\n", label);
        return false;
    }

    SurfaceSnapshot previousSurface;
    SurfaceSnapshot observedSurface;
    if (!downloadSurface(fixture, previousSurface)) {
        return false;
    }
    const auto previousAnchor = worldState.surfaceAnchor;
    const auto targetDirection = isDistantLanding
        ? scaleVector(previousAnchor.anchorDirection, -1.0)
        : engine::voxel::advanceSurfaceAnchorByLocalMeters(
              worldState.planetGrid, previousAnchor, eastwardShiftMeters, 0.0
          ).anchorDirection;
    if (isWalkingShift) {
        moveSurfaceCameraAndReanchor(worldState, static_cast<float>(eastwardShiftMeters), 0.0f, 0.0f);
    } else {
        landAtPlanetDirection(worldState, targetDirection);
        if (!worldState.pendingSurfaceTransition.pendingRegionSwitch ||
            worldState.pendingSurfaceTransition.isNearbyFootprintShift == isDistantLanding) {
            return false;
        }
    }
    const auto generationBeforeFailure = worldState.surfaceAnchorGeneration;
    const auto epochBeforeFailure = worldState.activeSurfaceBufferMacroEpoch;
    const auto probeGenerationBeforeFailure = worldState.latestSurfaceProbeResult.probeAnchorGeneration;
    const auto nextProbeSequenceBeforeFailure = fixture.resources.nextProbeSequence;
    auto attemptTransition = [&] {
        if (isWalkingShift) {
            return submitFrame(fixture, worldState, false);
        }
        renderer::preparePendingSurfaceTransition(fixture.resources, fixture.persistence, worldState);
        return true;
    };

    // Hide only the download resource. The real blocking readback rejects the request before publishing either payload.
    SDL_GPUTransferBuffer* downloadBuffer = std::exchange(fixture.resources.planetDownloadBuffer, nullptr);
    const bool failureAttemptRan = attemptTransition();
    fixture.resources.planetDownloadBuffer = downloadBuffer;
    renderer::advancePendingAsyncSurfaceCacheCapture(fixture.resources, fixture.persistence, true);
    const bool pendingAfterFailure = isWalkingShift
        ? worldState.pendingGpuShiftEastMeters == eastwardShiftMeters &&
            fixture.resources.nextProbeSequence == nextProbeSequenceBeforeFailure &&
            worldState.latestSurfaceProbeResult.probeAnchorGeneration == probeGenerationBeforeFailure &&
            probeGenerationBeforeFailure != generationBeforeFailure
        : worldState.pendingSurfaceTransition.pendingRegionSwitch && worldState.activeViewMode == ViewMode::OrbitalGlobe;
    const bool surfacePreserved = downloadSurface(fixture, observedSurface) &&
        preservesSurface(previousSurface, observedSurface);
    const bool retainedState = failureAttemptRan && pendingAfterFailure && surfacePreserved &&
        worldState.surfaceAnchorGeneration == generationBeforeFailure &&
        worldState.activeSurfaceBufferMacroEpoch == epochBeforeFailure &&
        computeVectorLength(subtractVectors(
            fixture.persistence.activeRegionHistory.currentAnchor.anchorDirection, previousAnchor.anchorDirection
        )) < 1.0e-12 &&
        fixture.persistence.activeRegionHistory.appliedShifts.empty() &&
        worldState.currentPlanetState.completedStepCount == 0U;
    if (!retainedState) {
        std::fprintf(
            stderr, "[test-gpu] FAILED (#156 %s): retry retained=%d, surface preserved=%d, surface epoch=%llu -> %llu\n",
            label, pendingAfterFailure, surfacePreserved, static_cast<unsigned long long>(epochBeforeFailure),
            static_cast<unsigned long long>(worldState.activeSurfaceBufferMacroEpoch)
        );
        return false;
    }

    if (!attemptTransition() || !downloadSurface(fixture, observedSurface)) {
        return false;
    }
    const std::size_t sampleIndex = isDistantLanding
        ? flatSurfaceIndex(0U, surfaceCenter, surfaceCenter)
        : flatSurfaceIndex(3U, engine::gpu::gpuSurfaceDomainDimension - 1U, surfaceCenter);
    const float originalTemperature = previousSurface.cells[sampleIndex].temperatureKelvin;
    const float rebuiltTemperature = observedSurface.cells[sampleIndex].temperatureKelvin;
    const double positionErrorMeters = configuration.planetRadiusMeters * computeVectorLength(subtractVectors(
        fixture.persistence.activeRegionHistory.currentAnchor.anchorDirection, targetDirection
    ));
    const bool readbackIsCurrent =
        worldState.currentPlanetState.completedStepCount == fixture.resources.gpuPlanetCommittedStepCount &&
        simulation::time::areSimulationClocksEqual(
            worldState.lastSynchronizedPlanetClock, fixture.resources.gpuPlanetCommittedClock
        );
    // The test uses a uniform source, so a newly exposed cell matches the cooled GPU planet's first cell.
    constexpr double reconstructionToleranceKelvin = 0.1;
    const double cooledTemperature = worldState.currentPlanetState.temperatureKelvin.front();
    const bool passed = readbackIsCurrent && worldState.activeViewMode == ViewMode::SurfaceVoxels &&
        !worldState.pendingSurfaceTransition.pendingRegionSwitch && worldState.pendingGpuShiftEastMeters == 0.0 &&
        worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch && positionErrorMeters < 1.0 &&
        worldState.latestSurfaceProbeResult.patchValidFlag > 0.5f &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration &&
        originalTemperature > cooledTemperature + reconstructionToleranceKelvin &&
        std::abs(rebuiltTemperature - cooledTemperature) <= reconstructionToleranceKelvin;
    std::printf(
        "[test-gpu] #156 %s: %s, surface %.3f -> %.3f K, planet %.3f K, position error %.6f m\n",
        label, passed ? "PASS" : "FAIL", originalTemperature, rebuiltTemperature, cooledTemperature, positionErrorMeters
    );
    return passed;
}

} // namespace

bool verifySurfaceReadbackRetry(const GraphicsDevice& graphicsDevice) {
    const bool distantPassed = verifySurfaceTransitionRetry(graphicsDevice, SurfaceTransition::DistantLanding);
    const bool nearbyPassed = verifySurfaceTransitionRetry(graphicsDevice, SurfaceTransition::NearbyLanding);
    const bool walkingPassed = verifySurfaceTransitionRetry(graphicsDevice, SurfaceTransition::WalkingShift);
    return distantPassed && nearbyPassed && walkingPassed;
}

bool verifySurfaceEditReadbackRetry(const GraphicsDevice& graphicsDevice) {
    using namespace simulation::time;
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    SurfaceReadbackFixture fixture;
    if (!prepareFixtureWithUnpublishedCooling(graphicsDevice, fixture, worldState, ViewMode::SurfaceVoxels)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#319 setup): expected a stale host snapshot\n");
        return false;
    }

    auto& resources = fixture.resources;
    auto& persistence = fixture.persistence;
    engine::voxel::SurfaceLocalModification edit{};
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = 1.0;
    edit.bedrockElevationDeltaMeters = 2.0f;

    const auto verifyRejected = [&](const char* scenario, const SurfaceSnapshot& beforeSurface) {
        const auto previousIdentifier = persistence.nextLocalModificationIdentifier;
        const auto previousSnapshotEpoch = persistence.activePlanetSnapshotEpoch;
        const auto previousSnapshotCount = persistence.recordedPlanetCellSnapshots.size();
        const auto previousModificationCount = persistence.activeRegionHistory.appliedModifications.size();
        const auto previousVisitedModificationCount = persistence.visitedRegionHistories.front().appliedModifications.size();
        const auto previousSiteCount = persistence.persistentModifiedSites.size();
        const auto previousSiteModificationCount = previousSiteCount == 0U
            ? 0U : persistence.persistentModifiedSites.front().modifications.size();
        const auto previousReadbackGeneration = resources.publishedPlanetReadbackGeneration;
        auto* downloadBuffer = std::exchange(resources.planetDownloadBuffer, nullptr);
        const bool editAccepted = renderer::commitLocalSurfaceModification(resources, persistence, worldState, edit);
        resources.planetDownloadBuffer = downloadBuffer;

        SurfaceSnapshot afterSurface;
        const bool surfacePreserved = downloadSurface(fixture, afterSurface) && preservesSurface(beforeSurface, afterSurface);
        const bool journalPreserved =
            persistence.nextLocalModificationIdentifier == previousIdentifier &&
            persistence.activePlanetSnapshotEpoch == previousSnapshotEpoch &&
            persistence.recordedPlanetCellSnapshots.size() == previousSnapshotCount &&
            persistence.activeRegionHistory.appliedModifications.size() == previousModificationCount &&
            persistence.visitedRegionHistories.front().appliedModifications.size() == previousVisitedModificationCount &&
            persistence.persistentModifiedSites.size() == previousSiteCount &&
            (previousSiteCount == 0U ||
                persistence.persistentModifiedSites.front().modifications.size() == previousSiteModificationCount);
        std::printf(
            "[test-gpu] #319 %s: accepted=%d surface preserved=%d journal preserved=%d sites=%zu\n",
            scenario, editAccepted, surfacePreserved, journalPreserved, persistence.persistentModifiedSites.size()
        );
        return !editAccepted && surfacePreserved && journalPreserved &&
            previousReadbackGeneration == resources.publishedPlanetReadbackGeneration &&
            !renderer::hasCurrentPlanetSnapshot(resources, worldState);
    };

    SurfaceSnapshot previousSurface;
    const auto previousPlanetSnapshotEpoch = persistence.activePlanetSnapshotEpoch;
    const double staleTemperature = worldState.currentPlanetState.temperatureKelvin.front();
    if (!downloadSurface(fixture, previousSurface) || !verifyRejected("unpublished cooling", previousSurface)) {
        return false;
    }

    SurfaceSnapshot editedSurface;
    if (!renderer::commitLocalSurfaceModification(resources, persistence, worldState, edit) ||
        !downloadSurface(fixture, editedSurface) ||
        !renderer::hasCurrentPlanetSnapshot(resources, worldState) ||
        persistence.nextLocalModificationIdentifier != 1U ||
        persistence.activeRegionHistory.appliedModifications.size() != 1U ||
        persistence.visitedRegionHistories.front().appliedModifications.size() != 1U ||
        persistence.persistentModifiedSites.size() != 1U) {
        std::fprintf(stderr, "[test-gpu] FAILED (#319 retry): expected one edit from the submitted planet\n");
        return false;
    }

    const auto& site = persistence.persistentModifiedSites.front();
    const auto freshSample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
        site.canonicalAnchor.anchorDirection
    );
    const auto center = flatSurfaceIndex(0U, surfaceCenter, surfaceCenter);
    const float bedrockChange = editedSurface.cells[center].bedrockElevationMeters -
        previousSurface.cells[center].bedrockElevationMeters;
    const double storedInteriorSpecificEnthalpy =
        (static_cast<double>(site.creationInteriorColumn.depthEnthalpyHigh) + site.creationInteriorColumn.depthEnthalpyLow) /
        site.creationInteriorColumn.thermalColumnDepthMeters;
    const auto replayPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
        worldState.planetGrid, worldState.planetConfiguration, site.canonicalAnchor,
        site.creationPlanetSnapshotEpoch, persistence.recordedPlanetCellSnapshots
    );
    const bool storedPatchMatches = site.hasCreationSpatialPatch && replayPatch.hasSpatialSamples &&
        site.creationSpatialPatch.triangleCount == replayPatch.triangleCount &&
        std::memcmp(
            site.creationSpatialPatch.triangles.data(), replayPatch.triangles.data(),
            replayPatch.triangleCount * sizeof(replayPatch.triangles.front())
        ) == 0;
    const bool freshSite =
        site.creationPlanetSnapshotEpoch > previousPlanetSnapshotEpoch &&
        site.creationPlanetSnapshotEpoch == persistence.activePlanetSnapshotEpoch &&
        storedPatchMatches && site.modifications.size() == 1U &&
        freshSample.temperatureKelvin < staleTemperature - 100.0 &&
        std::abs(site.creationAnchorSpecificEnthalpyEquivalentKelvin - freshSample.specificEnthalpyEquivalentKelvin) < 1.0e-6 &&
        std::abs(storedInteriorSpecificEnthalpy - freshSample.specificEnthalpyEquivalentKelvin) < 1.0e-3;
    std::printf(
        "[test-gpu] #319 retry: planet %.3f -> %.3f K, bedrock %+.6f m, fresh site=%d\n",
        staleTemperature, freshSample.temperatureKelvin, bedrockChange, freshSite
    );
    const bool bedrockMatches = std::abs(bedrockChange - edit.bedrockElevationDeltaMeters) <= 1.0e-4f;
    if (!freshSite || !bedrockMatches) {
        return false;
    }

    // Isolate the split-clock guard. Both scalar mirrors and the completed step count agree.
    const auto hostClock = makeSimulationClock(0x1p55);
    worldState.lastSynchronizedPlanetClock = hostClock;
    worldState.lastSyncedPlanetTimeSeconds = toTotalSeconds(hostClock);
    resources.gpuPlanetCommittedClock = advanceSimulationClock(hostClock, 0.125);
    resources.gpuPlanetCommittedElapsedSeconds = toTotalSeconds(resources.gpuPlanetCommittedClock);
    return resources.gpuPlanetCommittedElapsedSeconds == worldState.lastSyncedPlanetTimeSeconds &&
        resources.gpuPlanetCommittedStepCount == worldState.currentPlanetState.completedStepCount &&
        verifyRejected("split-clock mismatch", editedSurface);
}

} // namespace derivean::application::test
