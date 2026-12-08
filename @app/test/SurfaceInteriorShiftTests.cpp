// Cohesive interior shift, nearby landing, and cold replay GPU contracts with a shared fixture (378 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "SurfaceInteriorShiftTests.hpp"

#include "SurfaceHostBoundaryFixture.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {
namespace {

namespace renderer = render::simulation;
using engine::camera::ViewMode;
using renderer::SurfaceAnchorInteriorColumn;

struct InteriorShiftFixture {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    renderer::GpuSimulationResources resources{};
    renderer::SurfaceRegionPersistenceState persistence{};
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceReadback;

    ~InteriorShiftFixture() {
        renderer::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        renderer::releaseGpuSimulationResources(resources);
    }

    bool initialize(const render::device::GraphicsDevice& graphicsDevice, double metersBeforeBoundary) {
        world.surfaceAnchor = anchorBeforeEastwardHostBoundary(world, metersBeforeBoundary);
        auto& configuration = world.planetConfiguration;
        configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
        configuration.initialMeanTemperatureKelvin = 290.0;
        configuration.initialTemperatureAnomalyKelvin = 0.0;
        configuration.initialWaveAmplitudeMeters = 0.0;
        configuration.enableRadiativeCoolingToSpace = false;
        configuration.astronomyConfiguration.enableSolarInsolation = false;
        auto& interior = configuration.interiorConfiguration;
        interior.initialMantlePotentialTemperatureKelvin = 500.0;
        interior.initialMantlePerturbationRmsKelvin = 0.0;
        // A thin controlled reservoir makes four real-time conduction ticks measurable.
        interior.mantleEffectiveThermalThicknessMeters = 0.1;
        interior.initialCrustThicknessMeters = 1.0;
        interior.convectiveBoundaryLayerMinimumThicknessMeters = 1.0;
        interior.enableInteriorGeothermalHeat = true;
        interior.enableRadiogenicDecay = false;
        interior.enableCrustalGrowth = false;
        interior.enableMantleConvectionAndPlumes = false;
        world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
        world.currentPlanetState = world.initialPlanetState;
        engine::world::switchActiveViewMode(world, ViewMode::SurfaceVoxels);
        world.cameraState.surfacePositionMeters = {0.0f, 20.0f, 0.0f};
        if (!renderer::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
            return false;
        }
        world.requiresGpuPlanetReset = false;
        world.requiresGpuSurfaceReset = false;
        renderer::resetSurfaceRegionPersistence(persistence, world, true);
        return true;
    }

    bool submitFrame(double stepSeconds = 0.0, bool requestPlanetReadback = false) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        if (!renderer::beginFrameSubmission(commandBuffer, resources, persistence, world)) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            renderer::trackSubmittedFence(resources, persistence, nullptr, false, &world);
            return false;
        }
        if (stepSeconds > 0.0) {
            engine::world::advanceWorldSimulationClock(world, stepSeconds);
            ++world.completedSimulationSteps;
        }
        renderer::dispatchFrameSimulation(commandBuffer, resources, persistence, world, stepSeconds,
            {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, requestPlanetReadback);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        renderer::trackSubmittedFence(resources, persistence, fence, requestPlanetReadback, &world);
        return fence != nullptr;
    }

    bool readInterior(SurfaceAnchorInteriorColumn& column) {
        renderer::advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
        std::array<renderer::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledger{};
        return renderer::downloadActiveSurfaceAndLedger(resources, surfaceReadback, ledger, column);
    }

    void prepareLanding(const simulation::math::Vector3Double& direction) {
        engine::world::switchActiveViewMode(world, ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(world, direction);
        renderer::preparePendingSurfaceTransition(resources, persistence, world);
    }

    bool finishLanding() {
        for (unsigned frame = 0; frame < 16 && world.activeViewMode == ViewMode::OrbitalGlobe; ++frame) {
            if (!submitFrame()) {
                return false;
            }
            renderer::preparePendingSurfaceTransition(resources, persistence, world);
        }
        return world.activeViewMode == ViewMode::SurfaceVoxels;
    }

    bool land(const simulation::math::Vector3Double& direction) {
        prepareLanding(direction);
        return finishLanding();
    }
};

double mantleDeltaKelvin(const SurfaceAnchorInteriorColumn& column) {
    return static_cast<double>(column.mantleTemperatureDeltaHigh) + column.mantleTemperatureDeltaLow;
}

bool sameInterior(const SurfaceAnchorInteriorColumn& first, const SurfaceAnchorInteriorColumn& second) {
    return std::memcmp(&first, &second, sizeof(first)) == 0;
}

bool advanceWithOlderPendingReadback(InteriorShiftFixture& fixture, SurfaceAnchorInteriorColumn& evolved) {
    SurfaceAnchorInteriorColumn initial{};
    if (!fixture.readInterior(initial)) {
        return false;
    }
    for (unsigned tick = 1; tick <= 4; ++tick) {
        if (!fixture.submitFrame(engine::world::kCanonicalMicroStepSeconds, tick == 2U)) {
            return false;
        }
    }
    fixture.world.isSimulationPaused = true;
    const bool ready = fixture.readInterior(evolved) && mantleDeltaKelvin(evolved) < mantleDeltaKelvin(initial) &&
        fixture.resources.pendingPlanetReadbackFence != nullptr &&
        fixture.resources.pendingPlanetReadback.completedStepCount == 2U &&
        fixture.resources.gpuPlanetCommittedStepCount == 4U &&
        !renderer::hasCurrentPlanetSnapshot(fixture.resources, fixture.world);
    if (!ready) {
        std::fprintf(stderr,
            "[test-gpu] #188 fixture: expected evolved mantle and an older readback, mantle delta %.9f -> %.9f K\n",
            mantleDeltaKelvin(initial), mantleDeltaKelvin(evolved));
    }
    return ready;
}

bool verifySameHostShiftAndReplay(const render::device::GraphicsDevice& graphicsDevice) {
    InteriorShiftFixture fixture;
    SurfaceAnchorInteriorColumn evolved{};
    if (!fixture.initialize(graphicsDevice, 6.0) || !advanceWithOlderPendingReadback(fixture, evolved)) {
        return false;
    }
    const auto originalHost = fixture.world.surfaceAnchor.hostingPlanetCellIndex;
    const auto* pendingFence = fixture.resources.pendingPlanetReadbackFence;
    engine::world::moveSurfaceCameraAndReanchor(fixture.world, 4.0f, 0.0f, 0.0f);
    SurfaceAnchorInteriorColumn shifted{};
    const bool shiftedSuccessfully = fixture.world.surfaceAnchor.hostingPlanetCellIndex == originalHost &&
        fixture.submitFrame() && fixture.world.pendingGpuShiftEastMeters == 0.0 &&
        fixture.readInterior(shifted);
    const auto& shifts = fixture.persistence.activeRegionHistory.appliedShifts;
    const bool shiftPreservedInterior = shiftedSuccessfully && sameInterior(shifted, evolved) &&
        shifts.size() == 1U && !shifts.front().updatesInteriorColumn &&
        fixture.resources.pendingPlanetReadbackFence == pendingFence;
    std::fprintf(shiftPreservedInterior ? stdout : stderr,
        "[test-gpu] #188 same host %u, mantle delta %.9f -> %.9f K, pending readback retained=%d (%s)\n",
        originalHost, mantleDeltaKelvin(evolved), mantleDeltaKelvin(shifted),
        fixture.resources.pendingPlanetReadbackFence == pendingFence, shiftPreservedInterior ? "PASS" : "FAIL");
    if (!shiftedSuccessfully) {
        return false;
    }

    // Alternate shifts wider than D3 inside one host. The original interior must survive
    // compaction past the four physical ticks, even when the first snapshot attempt fails.
    constexpr unsigned shiftsToCompaction = 64;
    bool retainedOnSnapshotFailure = false;
    for (unsigned movement = 1U; movement <= shiftsToCompaction; ++movement) {
        const float distanceMeters = movement % 2U == 0U ? 40000.0f : -40000.0f;
        engine::world::moveSurfaceCameraAndReanchor(fixture.world, distanceMeters, 0.0f, 0.0f);
        auto* downloadBuffer = fixture.resources.surfaceAnchorInteriorDownloadBuffer;
        const bool withholdSnapshot = movement == shiftsToCompaction - 1U;
        if (withholdSnapshot) {
            fixture.resources.surfaceAnchorInteriorDownloadBuffer = nullptr;
        }
        const bool submitted = fixture.submitFrame();
        fixture.resources.surfaceAnchorInteriorDownloadBuffer = downloadBuffer;
        if (!submitted || fixture.world.surfaceAnchor.hostingPlanetCellIndex != originalHost ||
            fixture.world.pendingGpuShiftEastMeters != 0.0) {
            return false;
        }
        if (withholdSnapshot) {
            retainedOnSnapshotFailure = shifts.size() == shiftsToCompaction &&
                fixture.persistence.activeRegionHistory.creationEventIndex == 0U;
        }
    }
    const auto& history = fixture.persistence.activeRegionHistory;
    const bool compactionPassed = retainedOnSnapshotFailure && history.creationEventIndex == 4U &&
        shifts.size() <= engine::gpu::gpuSurfaceDomainCount && sameInterior(history.creationInteriorColumn, evolved);
    std::fprintf(compactionPassed ? stdout : stderr,
        "[test-gpu] #188 same-host compaction: snapshot failure retained=%d, creation event=%llu, shifts=%zu (%s)\n",
        retainedOnSnapshotFailure, static_cast<unsigned long long>(history.creationEventIndex),
        shifts.size(), compactionPassed ? "PASS" : "FAIL");

    const auto endpoint = fixture.world.surfaceAnchor.anchorDirection;
    constexpr std::array<simulation::math::Vector3Double, 5> evictionDirections = {{
        {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}
    }};
    for (const auto& direction : evictionDirections) {
        if (!fixture.land(direction)) {
            return false;
        }
    }
    renderer::advancePendingAsyncSurfaceCacheCapture(fixture.resources, fixture.persistence, true);
    const bool evicted = std::none_of(fixture.persistence.surfaceRegionCache.begin(),
        fixture.persistence.surfaceRegionCache.end(), [&](const auto& entry) {
            const auto& direction = entry.surfaceAnchor.anchorDirection;
            return entry.hasValidSnapshot && direction.coordinateX == endpoint.coordinateX &&
                direction.coordinateY == endpoint.coordinateY && direction.coordinateZ == endpoint.coordinateZ;
        });
    SurfaceAnchorInteriorColumn replayed{};
    const bool replayPassed = evicted && fixture.land(endpoint) && fixture.readInterior(replayed) &&
        sameInterior(replayed, evolved);
    std::fprintf(replayPassed ? stdout : stderr,
        "[test-gpu] #188 evicted replay, mantle delta %.9f -> %.9f K (%s)\n",
        mantleDeltaKelvin(evolved), mantleDeltaKelvin(replayed), replayPassed ? "PASS" : "FAIL");
    return shiftPreservedInterior && compactionPassed && replayPassed;
}

bool verifyChangedHostShift(const render::device::GraphicsDevice& graphicsDevice) {
    InteriorShiftFixture fixture;
    SurfaceAnchorInteriorColumn evolved{};
    if (!fixture.initialize(graphicsDevice, 2.0) || !advanceWithOlderPendingReadback(fixture, evolved)) {
        return false;
    }
    const auto originalHost = fixture.world.surfaceAnchor.hostingPlanetCellIndex;
    engine::world::moveSurfaceCameraAndReanchor(fixture.world, 4.0f, 0.0f, 0.0f);
    const auto newHost = fixture.world.surfaceAnchor.hostingPlanetCellIndex;
    if (newHost == originalHost) {
        return false;
    }

    // Hide the mantle transfer buffer for the first attempt so freshness cannot be manufactured by the fixture.
    auto* mantleDownloadBuffer = fixture.resources.planetMantleLayerDownloadBuffer;
    fixture.resources.planetMantleLayerDownloadBuffer = nullptr;
    const bool submittedWithoutReadback = fixture.submitFrame();
    fixture.resources.planetMantleLayerDownloadBuffer = mantleDownloadBuffer;
    SurfaceAnchorInteriorColumn deferred{};
    const bool deferredUntilFresh = submittedWithoutReadback && fixture.world.pendingGpuShiftEastMeters == 4.0 &&
        fixture.persistence.activeRegionHistory.appliedShifts.empty() &&
        fixture.readInterior(deferred) && sameInterior(deferred, evolved);

    SurfaceAnchorInteriorColumn shifted{};
    const bool readAfterRetry = fixture.submitFrame() && fixture.readInterior(shifted);
    const auto& shifts = fixture.persistence.activeRegionHistory.appliedShifts;
    const auto expected = renderer::sampleAuthoritativeHostInteriorColumn(fixture.world, fixture.world.surfaceAnchor);
    const bool pass = deferredUntilFresh && readAfterRetry && fixture.world.pendingGpuShiftEastMeters == 0.0 &&
        renderer::hasCurrentPlanetSnapshot(fixture.resources, fixture.world) &&
        fixture.world.currentPlanetState.completedStepCount == 4U && sameInterior(shifted, expected) &&
        shifts.size() == 1U && shifts.front().updatesInteriorColumn &&
        sameInterior(shifted, shifts.front().targetInteriorColumn);
    std::fprintf(pass ? stdout : stderr,
        "[test-gpu] #188 changed host %u -> %u, deferred=%d, snapshot step=%llu, mantle delta %.9f K (%s)\n",
        originalHost, newHost, deferredUntilFresh,
        static_cast<unsigned long long>(fixture.world.currentPlanetState.completedStepCount),
        mantleDeltaKelvin(shifted), pass ? "PASS" : "FAIL");
    return pass;
}

bool verifyNearbyLandingInterior(
    const render::device::GraphicsDevice& graphicsDevice,
    float shiftMeters,
    bool changesHost
) {
    const double metersBeforeBoundary = changesHost ? 2.0 : 6.0;
    SurfaceAnchorInteriorColumn liveColumn{};
    {
        InteriorShiftFixture live;
        SurfaceAnchorInteriorColumn evolved{};
        if (!live.initialize(graphicsDevice, metersBeforeBoundary) || !advanceWithOlderPendingReadback(live, evolved)) {
            return false;
        }
        engine::world::moveSurfaceCameraAndReanchor(live.world, shiftMeters, 0.0f, 0.0f);
        if (!live.submitFrame() || live.world.pendingGpuShiftEastMeters != 0.0 || !live.readInterior(liveColumn)) {
            return false;
        }
    }

    InteriorShiftFixture landing;
    SurfaceAnchorInteriorColumn evolved{};
    if (!landing.initialize(graphicsDevice, metersBeforeBoundary) || !advanceWithOlderPendingReadback(landing, evolved)) {
        return false;
    }
    const auto departureAnchor = landing.world.surfaceAnchor;
    const auto targetAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        landing.world.planetGrid, departureAnchor, shiftMeters, 0.0
    );
    SurfaceAnchorInteriorColumn landedColumn{};
    if ((targetAnchor.hostingPlanetCellIndex != departureAnchor.hostingPlanetCellIndex) != changesHost ||
        !landing.land(targetAnchor.anchorDirection) || !landing.readInterior(landedColumn)) {
        return false;
    }
    const auto& shifts = landing.persistence.activeRegionHistory.appliedShifts;
    const auto expectedColumn = changesHost
        ? renderer::sampleAuthoritativeHostInteriorColumn(landing.world, landing.world.surfaceAnchor)
        : evolved;
    const bool directPassed = shifts.size() == 1U && shifts.front().updatesInteriorColumn == changesHost &&
        (!changesHost || (renderer::hasCurrentPlanetSnapshot(landing.resources, landing.world) &&
            sameInterior(shifts.front().targetInteriorColumn, expectedColumn))) &&
        sameInterior(landedColumn, expectedColumn) && sameInterior(landedColumn, liveColumn);
    std::fprintf(directPassed ? stdout : stderr,
        "[test-gpu] #337 nearby landing %+.0f m %u -> %u: columns match=%d, journal replaces interior=%d (%s)\n",
        shiftMeters, departureAnchor.hostingPlanetCellIndex, targetAnchor.hostingPlanetCellIndex,
        sameInterior(landedColumn, liveColumn), shifts.size() == 1U && shifts.front().updatesInteriorColumn,
        directPassed ? "PASS" : "FAIL");

    if (!landing.land(simulation::math::scaleVector(targetAnchor.anchorDirection, -1.0))) {
        return false;
    }
    renderer::advancePendingAsyncSurfaceCacheCapture(landing.resources, landing.persistence, true);
    landing.persistence.surfaceRegionCache.clear();
    landing.persistence.replayStepBudgetPerFrame = 1U;
    landing.prepareLanding(targetAnchor.anchorDirection);
    const auto& replay = landing.persistence.replayState;
    if (!replay.isActive || replay.replayShifts.size() != 1U ||
        replay.replayAnchor.hostingPlanetCellIndex != departureAnchor.hostingPlanetCellIndex) {
        return false;
    }

    // Queue a same-host redirect while GPU replay is still reconstructing the departing anchor.
    const auto redirectAnchor = engine::voxel::advanceSurfaceAnchorByLocalMeters(
        landing.world.planetGrid, landing.world.surfaceAnchor, changesHost ? 4.0 : -8.0, 0.0
    );
    if (redirectAnchor.hostingPlanetCellIndex != targetAnchor.hostingPlanetCellIndex) {
        return false;
    }
    landing.prepareLanding(redirectAnchor.anchorDirection);
    const bool recordedRedirect = replay.isActive && replay.replayShifts.size() == 2U &&
        replay.replayShifts.front().updatesInteriorColumn == changesHost && !replay.replayShifts.back().updatesInteriorColumn;
    SurfaceAnchorInteriorColumn replayedColumn{};
    const bool completedReplay = landing.finishLanding() && landing.readInterior(replayedColumn);
    const bool replayPassed = recordedRedirect && completedReplay && sameInterior(replayedColumn, expectedColumn);
    std::fprintf(replayPassed ? stdout : stderr,
        "[test-gpu] #337 cold replay %+.0f m and same-host redirect %u -> %u: column matches=%d (%s)\n",
        shiftMeters, departureAnchor.hostingPlanetCellIndex, targetAnchor.hostingPlanetCellIndex,
        completedReplay && sameInterior(replayedColumn, expectedColumn), replayPassed ? "PASS" : "FAIL");
    return directPassed && replayPassed;
}

} // namespace

bool verifySurfaceInteriorShift(const render::device::GraphicsDevice& graphicsDevice) {
    const bool sameHostPassed = verifySameHostShiftAndReplay(graphicsDevice);
    const bool changedHostPassed = verifyChangedHostShift(graphicsDevice);
    const bool sameHostLandingPassed = verifyNearbyLandingInterior(graphicsDevice, 4.0f, false);
    const bool sameHostOuterDomainLandingPassed = verifyNearbyLandingInterior(graphicsDevice, -4096.0f, false);
    const bool changedHostLandingPassed = verifyNearbyLandingInterior(graphicsDevice, 4.0f, true);
    return sameHostPassed && changedHostPassed &&
        sameHostLandingPassed && sameHostOuterDomainLandingPassed && changedHostLandingPassed;
}

} // namespace derivean::application::test
