// Landing persistence checks share the same GPU fixtures for nearby shifts, detours, and replay (400 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "math/type/Vector3Double.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <span>
#include <vector>

namespace derivean::application::test {

bool verifyRedirectedReplayAndShiftedCouplingBudget72(const render::device::GraphicsDevice& graphicsDevice);

namespace {

bool verifyNearbyRoundTripAndRemainderProbe(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& detourEngine,
    engine::world::SimulationWorldState& detourWorld,
    const derivean::simulation::math::Vector3Double& siteADirection
) {
    std::vector<engine::gpu::GpuSurfaceCellState> preShiftStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> preShiftLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(preShiftStates) ||
        !detourEngine.downloadSurfaceBoundaryLedger(preShiftLedger)) {
        return false;
    }

    // Inject a 258 m test peak in Domain 3 at (300, 256) (physical east = +2848 m).
    constexpr float peakDepthMeters = 258.0f;
    constexpr auto peakDomain = 3U;
    const std::size_t peakIndex = flatSurfaceIndex(peakDomain, 300U, 256U);
    const std::size_t southNeighborIndex = flatSurfaceIndex(peakDomain, 300U, 255U);
    preShiftStates[peakIndex].fluidDepthMeters = peakDepthMeters;
    preShiftStates[peakIndex].depthTemperatureProduct = peakDepthMeters * preShiftStates[peakIndex].temperatureKelvin;
    // Isolate the shift fixture from geothermal history accumulated by earlier steps at this site.
    const std::size_t domainStart = flatSurfaceIndex(peakDomain, 0U, 0U);
    const auto domainColumns = std::span{preShiftStates}.subspan(domainStart, engine::gpu::gpuSurfaceCellsPerDomain);
    for (auto& column : domainColumns) {
        column.cumulativeGeothermalDepthEnthalpyHigh = 0.0f;
        column.cumulativeGeothermalDepthEnthalpyLow = 0.0f;
    }
    // An eastward shift evicts this west-edge column while the peak remains resident.
    const auto departingIndex = flatSurfaceIndex(peakDomain, 0U, 256U);
    preShiftStates[departingIndex].cumulativeGeothermalDepthEnthalpyHigh = -2.0f;
    preShiftStates[departingIndex].cumulativeGeothermalDepthEnthalpyLow = 0x1p-22f;
    preShiftStates[peakIndex].cumulativeGeothermalDepthEnthalpyHigh = 1.0f;
    const float expectedProbeDepthMeters = 0.5f * (peakDepthMeters + preShiftStates[southNeighborIndex].fluidDepthMeters);
    if (!detourEngine.uploadSurfaceStatesBlocking(preShiftStates)) {
        return false;
    }
    const DomainIntegratedBudgets preShiftBudgets = integrateSurfaceBudgets(preShiftStates);

    const auto oldAnchor = detourWorld.surfaceAnchor;
    const double eastOffsetRadians = 80.0 / detourWorld.planetConfiguration.planetRadiusMeters;
    const auto nearbyEastDirection = derivean::simulation::math::normalizeVector(
        derivean::simulation::math::addVectors(
            oldAnchor.anchorDirection,
            derivean::simulation::math::scaleVector(oldAnchor.eastAxis, eastOffsetRadians)
        )
    );

    detourWorld.isSimulationPaused = true;
    const double pausedClock = detourWorld.elapsedSimulationSeconds;
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, nearbyEastDirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);

    // At east +2768 m (+2848 - 80 m), the 16 m remainder aligns the ray with the peak's east coordinate.
    // North 0 m is midway between the peak row and its southern neighbor.
    {
        SDL_GPUCommandBuffer* probeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        detourEngine.dispatchFrameSimulation(
            probeCommandBuffer, detourWorld, 0.0,
            glm::vec3{2768.0f, 30.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
        detourEngine.trackSubmittedFence(probeFence, false);
        detourEngine.pollCompletedReadbacks(detourWorld, true);
    }
    const auto& peakProbe = detourEngine.latestProbeResult();
    if (peakProbe.hitFoundFlag < 0.5f || std::abs(peakProbe.fluidDepthMeters - expectedProbeDepthMeters) > 0.05f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#72 Domain 3 16m remainder probe): hit=%.0f depth=%.3f m (expected %.3f m at east=+2768 m)\n",
            peakProbe.hitFoundFlag, peakProbe.fluidDepthMeters, expectedProbeDepthMeters
        );
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> postShiftStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> postShiftLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(postShiftStates) ||
        !detourEngine.downloadSurfaceBoundaryLedger(postShiftLedger)) {
        return false;
    }

    for (std::uint32_t north = 0U; north < 512U; north += 16U) {
        for (std::uint32_t east = 0U; east < 432U; east += 16U) {
            const auto& shiftedCell = postShiftStates[flatSurfaceIndex(1U, east, north)];
            const auto& originalCell = preShiftStates[flatSurfaceIndex(1U, east + 80U, north)];
            if (shiftedCell.fluidDepthMeters != originalCell.fluidDepthMeters ||
                shiftedCell.temperatureKelvin != originalCell.temperatureKelvin) {
                std::fprintf(stderr, "[test-gpu] FAILED (#72): nearby 80 m shift corrupted Domain 1 overlap at (%u,%u)!\n", east, north);
                return false;
            }
        }
    }

    const float shiftedFineCenterDepth = postShiftStates[flatSurfaceIndex(0U, 256U, 256U)].fluidDepthMeters;
    const float expectedFineDepthFromParent = 4.0f + (preShiftStates[flatSurfaceIndex(1U, 336U, 256U)].fluidDepthMeters - 16.0f);
    if (std::abs(shiftedFineCenterDepth - expectedFineDepthFromParent) > 0.05f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): Domain 0 center %.4f m != parent %.4f m!\n", shiftedFineCenterDepth, expectedFineDepthFromParent);
        return false;
    }

    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> shiftOnlyLedger{};
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const auto& before = preShiftLedger[d];
        const auto& after = postShiftLedger[d];
        auto& shift = shiftOnlyLedger[d];
        shift.cumulativeBoundaryVolumeCubicMetersHigh =
            after.cumulativeBoundaryVolumeCubicMetersHigh - before.cumulativeBoundaryVolumeCubicMetersHigh;
        shift.cumulativeBoundaryVolumeCubicMetersLow =
            after.cumulativeBoundaryVolumeCubicMetersLow - before.cumulativeBoundaryVolumeCubicMetersLow;
        shift.cumulativeBoundaryEnthalpyKelvinCubicMetersHigh =
            after.cumulativeBoundaryEnthalpyKelvinCubicMetersHigh - before.cumulativeBoundaryEnthalpyKelvinCubicMetersHigh;
        shift.cumulativeBoundaryEnthalpyKelvinCubicMetersLow =
            after.cumulativeBoundaryEnthalpyKelvinCubicMetersLow - before.cumulativeBoundaryEnthalpyKelvinCubicMetersLow;
        shift.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh =
            after.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh - before.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh;
        shift.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow =
            after.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow - before.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow;
        shift.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersHigh =
            after.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersHigh -
            before.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersHigh;
        shift.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersLow =
            after.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersLow -
            before.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersLow;
    }
    const double shiftedGeothermal =
        readSurfaceShiftedGeothermalEnthalpyKelvinCubicMeters(postShiftLedger[peakDomain]) -
        readSurfaceShiftedGeothermalEnthalpyKelvinCubicMeters(preShiftLedger[peakDomain]);
    const double spacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[peakDomain];
    const double expectedShiftedGeothermal =
        -readSurfaceGeothermalDepthEnthalpy(preShiftStates[departingIndex]) * spacingMeters * spacingMeters;
    if (shiftedGeothermal != expectedShiftedGeothermal) {
        std::fprintf(stderr, "[test-gpu] FAILED (#191 shifted geothermal): got %.9f, expected %.9f K*m^3\n",
            shiftedGeothermal, expectedShiftedGeothermal);
        return false;
    }

    if (!verifyLedgerMatchesIntegratedChange("after-80m-nearby-shift", preShiftBudgets, integrateSurfaceBudgets(postShiftStates), shiftOnlyLedger)) {
        return false;
    }

    // Immediate paused return to Site A must preserve ALL 262,144 finest cells bit-for-bit.
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> returnedStates;
    if (!detourEngine.downloadActiveSurfaceStates(returnedStates)) {
        return false;
    }
    if (detourWorld.elapsedSimulationSeconds != pausedClock ||
        std::memcmp(preShiftStates.data(), returnedStates.data(), preShiftStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): paused 80 m nearby round-trip altered Site A fine lava!\n");
        return false;
    }
    return true;
}

bool verifySixSiteCacheEvictionSurvival(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState evictionWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(evictionWorld, engine::camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine evictionEngine;
    if (!evictionEngine.initialize(graphicsDevice, evictionWorld)) {
        return false;
    }

    const auto siteADirection = evictionWorld.surfaceAnchor.anchorDirection;
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, evictionEngine, evictionWorld, 0.016);
    }
    evictionWorld.isSimulationPaused = true;
    const double pausedClock = evictionWorld.elapsedSimulationSeconds;

    std::vector<engine::gpu::GpuSurfaceCellState> siteABeforeTravel;
    if (!evictionEngine.downloadActiveSurfaceStates(siteABeforeTravel)) {
        evictionEngine.shutdown();
        return false;
    }

    const std::array<derivean::simulation::math::Vector3Double, 6> sixDistantPoles = {{
        {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0},
        {0.0, 0.0, 1.0}, {0.0, 0.0, -1.0},
    }};
    for (const auto& poleDirection : sixDistantPoles) {
        engine::world::switchActiveViewMode(evictionWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(evictionWorld, poleDirection);
        evictionEngine.preparePendingSurfaceTransition(evictionWorld);
    }

    engine::world::switchActiveViewMode(evictionWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(evictionWorld, siteADirection);
    evictionEngine.preparePendingSurfaceTransition(evictionWorld);
    while (evictionEngine.isSurfaceTransitionInProgress()) {
        stepEngineDesktopOrder(graphicsDevice, evictionEngine, evictionWorld, 0.016);
    }

    std::vector<engine::gpu::GpuSurfaceCellState> siteAAfterReturn;
    const bool downloaded = evictionEngine.downloadActiveSurfaceStates(siteAAfterReturn);
    evictionEngine.shutdown();
    if (!downloaded) {
        return false;
    }

    if (evictionWorld.elapsedSimulationSeconds != pausedClock ||
        evictionWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        std::memcmp(siteABeforeTravel.data(), siteAAfterReturn.data(), siteABeforeTravel.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): returning to Site A after 6-site LRU eviction altered paused terrain!\n");
        return false;
    }
    return true;
}

} // namespace

bool verifyLandingPersistenceAndWorldAccounting(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine referenceEngine;
    render::simulation::GpuSimulationEngine detourEngine;
    if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
        !detourEngine.initialize(graphicsDevice, detourWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> initialSurfaceStates;
    if (!detourEngine.downloadActiveSurfaceStates(initialSurfaceStates)) {
        return false;
    }
    const DomainIntegratedBudgets initialBudgets = integrateSurfaceBudgets(initialSurfaceStates);
    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    // 1. Live steps + boundary ledger verification.
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }
    std::vector<engine::gpu::GpuSurfaceCellState> evolvedSiteA;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> evolvedLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(evolvedSiteA) ||
        !detourEngine.downloadSurfaceBoundaryLedger(evolvedLedger) ||
        !verifyLedgerMatchesIntegratedChange("after-10-live-steps", initialBudgets, integrateSurfaceBudgets(evolvedSiteA), evolvedLedger)) {
        return false;
    }

    // 2. Same-site re-landing preserves state bit-identically.
    const double clockBeforeReland = detourWorld.elapsedSimulationSeconds;
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> afterReland;
    if (!detourEngine.downloadActiveSurfaceStates(afterReland) ||
        detourWorld.elapsedSimulationSeconds != clockBeforeReland ||
        std::memcmp(evolvedSiteA.data(), afterReland.data(), evolvedSiteA.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): same-site re-landing altered live evolved surface state!\n");
        return false;
    }

    // 3. Variable-dt detour (10 alternating 10 ms / 22 ms frames + return).
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        const double variableDeltaSeconds = (stepIndex % 2 == 0) ? 0.010 : 0.022;
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, variableDeltaSeconds);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, variableDeltaSeconds);
    }
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    while (detourEngine.isSurfaceTransitionInProgress()) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    std::vector<engine::gpu::GpuSurfaceCellState> refAfterVarDetour;
    std::vector<engine::gpu::GpuSurfaceCellState> detAfterVarDetour;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> postDetourLedger{};
    if (!referenceEngine.downloadActiveSurfaceStates(refAfterVarDetour) ||
        !detourEngine.downloadActiveSurfaceStates(detAfterVarDetour) ||
        !detourEngine.downloadSurfaceBoundaryLedger(postDetourLedger) ||
        std::memcmp(refAfterVarDetour.data(), detAfterVarDetour.data(), refAfterVarDetour.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0 ||
        !verifyLedgerMatchesIntegratedChange("after-variable-dt-detour", initialBudgets, integrateSurfaceBudgets(detAfterVarDetour), postDetourLedger)) {
        return false;
    }

    // 4. Long detour (320 x 16 ms = 5.12 s) + non-blocking frame-budgeted return.
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    while (detourEngine.isSurfaceTransitionInProgress()) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }
    for (int batchIndex = 0; batchIndex < 5; ++batchIndex) {
        SDL_GPUCommandBuffer* refBatch = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        SDL_GPUCommandBuffer* detBatch = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int stepInBatch = 0; stepInBatch < 64; ++stepInBatch) {
            const double refDelta = engine::world::consumeFrameSimulationDeltaSeconds(referenceWorld, 0.016);
            const double detDelta = engine::world::consumeFrameSimulationDeltaSeconds(detourWorld, 0.016);
            referenceEngine.dispatchFrameSimulation(refBatch, referenceWorld, refDelta, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false);
            detourEngine.dispatchFrameSimulation(detBatch, detourWorld, detDelta, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false);
        }
        SDL_SubmitGPUCommandBuffer(refBatch);
        SDL_SubmitGPUCommandBuffer(detBatch);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    const auto initiateStart = std::chrono::steady_clock::now();
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    const double initiateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - initiateStart).count();
    if (!detourEngine.isSurfaceTransitionInProgress() || detourWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72 budgeted replay): 320-step return did not enter non-blocking catch-up!\n");
        return false;
    }

    double worstReplayFrameMs = initiateMs;
    int catchUpFrames = 0;
    while (detourEngine.isSurfaceTransitionInProgress() && catchUpFrames < 120) {
        const auto frameStart = std::chrono::steady_clock::now();
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
        worstReplayFrameMs = std::max(
            worstReplayFrameMs,
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count()
        );
        ++catchUpFrames;
    }
    if (detourEngine.isSurfaceTransitionInProgress() ||
        detourWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        initiateMs > 60.0 || worstReplayFrameMs > 60.0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72 budgeted replay): initiate=%.1f ms, worstFrame=%.1f ms, frames=%d\n", initiateMs, worstReplayFrameMs, catchUpFrames);
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> refAfterLong;
    std::vector<engine::gpu::GpuSurfaceCellState> detAfterLong;
    if (!referenceEngine.downloadActiveSurfaceStates(refAfterLong) ||
        !detourEngine.downloadActiveSurfaceStates(detAfterLong) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld) ||
        !detourEngine.syncCurrentPlanetStateBlocking(detourWorld) ||
        std::memcmp(refAfterLong.data(), detAfterLong.data(), refAfterLong.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): 320-step budgeted detour diverged from reference!\n");
        return false;
    }

    const double massDelta = std::abs(detourWorld.latestPlanetDiagnostics.totalFluidMassKilograms - referenceWorld.latestPlanetDiagnostics.totalFluidMassKilograms) / referenceWorld.latestPlanetDiagnostics.totalFluidMassKilograms;
    const double thermalDelta = std::abs(detourWorld.latestPlanetDiagnostics.totalThermalEnergyJoules - referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules) / referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules;
    if (massDelta > 1.0e-12 || thermalDelta > 1.0e-12) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): planet budgets diverged mass=%.3e thermal=%.3e\n", massDelta, thermalDelta);
        return false;
    }

    const bool nearbyPassed = verifyNearbyRoundTripAndRemainderProbe(graphicsDevice, detourEngine, detourWorld, siteADirection);
    referenceEngine.shutdown();
    detourEngine.shutdown();
    return nearbyPassed &&
           verifySixSiteCacheEvictionSurvival(graphicsDevice) &&
           verifyRedirectedReplayAndShiftedCouplingBudget72(graphicsDevice);
}

} // namespace derivean::application::test
