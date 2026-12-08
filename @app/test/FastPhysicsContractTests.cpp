// Cohesive sub-2-second GPU physics & mathematics contract loop verifying live conservation, AMR coupling, +100y radiative/solar/interior/isostasy evolution, #95 cap/remelt felsic balance, sky fallback, #110 player collision, #136 production pass-plan parity, #138 East-positive longitude parity, and live scheduler accounting (299 lines).
#include "GeothermalFluxDiagnosticTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "LiveSimulationSchedulerTests.hpp"
#include "LongitudeSignContractTests.hpp"
#include "ProductionPassPlanContractTests.hpp"
#include "TeleportRayReanchorTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

bool verifyFastPhysicsAndMathContracts(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyLiveSimulationScheduler()) {
        return false;
    }

    using namespace derivean::simulation;
    const auto suiteStartTime = std::chrono::steady_clock::now();
    constexpr double kYearSeconds = 365.25 * 86400.0;

    // 1. Live GPU continuum + walk reanchor + mass & 5-term energy budget + AMR coupling (#73) + same-site landing (#72).
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    if (!verifyLongitudeSignFastContracts138(world) || !verifyTeleportRayReanchor()) {
        return false;
    }
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.surfacePitchRadians = -0.35f;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    const auto probeRay = engine::camera::computeCameraRayFromNormalizedScreen(
        world.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );
    for (int step = 0; step < 8; ++step) {
        if (step == 4) {
            engine::world::moveSurfaceCameraAndReanchor(world, 4.0f, 4.0f, 0.0f);
        }
        const double dt = engine::world::consumeFrameSimulationDeltaSeconds(world, 0.016);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const bool verifyFirstGeothermalReadback = step == 0;
        const bool requestPlanetDiagnostics = verifyFirstGeothermalReadback || step == 7;
        engine.dispatchFrameSimulation(cmd, world, dt, probeRay.origin, probeRay.directionUnit, requestPlanetDiagnostics);
        if (requestPlanetDiagnostics) {
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
            engine.trackSubmittedFence(fence, true);
        } else {
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        if (verifyFirstGeothermalReadback) {
            engine.pollCompletedReadbacks(world, true);
            if (!verifyGeothermalFluxMaximum(world)) {
                return false;
            }
        }
    }
    engine.pollCompletedReadbacks(world, true);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    const auto liveDiag = world.latestPlanetDiagnostics;
    const auto liveProbe = engine.latestProbeResult();
    const bool liveOk =
        (liveProbe.hitFoundFlag > 0.5f) &&
        (std::abs(liveDiag.relativeMassDrift) < 1.0e-5) &&
        (std::abs(liveDiag.relativeEnergyBudgetDrift) < 1.0e-9);
    if (!liveOk) {
        std::fprintf(
            stderr,
            "[test-fast] FAILED (live conservation/probe): hit=%.1f massDrift=%.2e energyDrift=%.2e\n",
            liveProbe.hitFoundFlag, liveDiag.relativeMassDrift, liveDiag.relativeEnergyBudgetDrift
        );
        engine.shutdown();
        return false;
    }

    // Same-site re-landing bit-exactness (#72).
    std::vector<engine::gpu::GpuSurfaceCellState> beforeReland;
    std::vector<engine::gpu::GpuSurfaceCellState> afterReland;
    const bool downloadedBefore = engine.downloadActiveSurfaceStates(beforeReland);
    const auto savedDir = world.surfaceAnchor.anchorDirection;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(world, savedDir);
    engine.preparePendingSurfaceTransition(world);
    const bool downloadedAfter = engine.downloadActiveSurfaceStates(afterReland);
    const bool sameSiteExact =
        downloadedBefore && downloadedAfter &&
        beforeReland.size() == afterReland.size() &&
        std::memcmp(beforeReland.data(), afterReland.data(), beforeReland.size() * sizeof(engine::gpu::GpuSurfaceCellState)) == 0;
    if (!sameSiteExact) {
        std::fprintf(stderr, "[test-fast] FAILED (#72 same-site re-landing bit-exactness)\n");
        engine.shutdown();
        return false;
    }

    // Two-way AMR surface coupling determinism & reflux conservation (#73).
    if (!verifyDeterministicSurfaceCouplingOverlap(graphicsDevice, engine)) {
        engine.shutdown();
        return false;
    }

    // 2. Sky-ray fallback over depression (+0.5 / +0.1 rad -> no hit) & distant horizon hit beyond D3 (#107).
    {
        engine::gpu::GpuSurfaceProbeResult missProbe{};
        const auto startSample = planet::samplePlanetContinuousAtDirection(
            world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
        );
        world.cameraState.isWalkModeEnabled = false;
        world.cameraState.surfacePositionMeters =
            glm::vec3{0.0f, static_cast<float>(startSample.surfaceElevationOffsetMeters) + 1.85f, 0.0f};
        world.cameraState.surfacePitchRadians = 0.5f;
        const auto sky05 = engine::world::buildFrameDiagnosticReport(world, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
        world.cameraState.surfacePitchRadians = 0.1f;
        const auto sky01 = engine::world::buildFrameDiagnosticReport(world, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
        world.cameraState.surfacePositionMeters.y = 5000.0f;
        world.cameraState.surfacePitchRadians = -0.14f;
        const auto horizonRep =
            engine::world::buildFrameDiagnosticReport(world, missProbe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
        const double maxHorizCoord = std::max(
            std::abs(horizonRep.inspectedVoxelColumn.localEastMeters),
            std::abs(horizonRep.inspectedVoxelColumn.localNorthMeters)
        );
        if (sky05.inspectedVoxelColumn.hasValidHit || sky01.inspectedVoxelColumn.hasValidHit ||
            !horizonRep.inspectedVoxelColumn.hasValidHit || maxHorizCoord < 16300.0) {
            std::fprintf(
                stderr,
                "[test-fast] FAILED (#107 sky/horizon fallback): sky05=%d sky01=%d horiz=%d (%.1f m)\n",
                sky05.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                sky01.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                horizonRep.inspectedVoxelColumn.hasValidHit ? 1 : 0,
                maxHorizCoord
            );
            engine.shutdown();
            return false;
        }
    }

    // 3. Orbital +100y time-warp on GPU: radiative cooling, solidification lockup (#77), solar insolation (#79),
    //    emergent Rayleigh-Benard plumes (#106), Airy isostasy (#95), and 5-term energy + crust/mantle closure.
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::queueOrbitalTimeWarpDuration(world, 100.0 * kYearSeconds);
    while (engine::world::remainingOrbitalTimeJumpSeconds(world) > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const std::uint32_t dispatchedSteps = engine.dispatchOrbitalTimeWarpBudget(cmd, world, 256U);
        SDL_SubmitGPUCommandBuffer(cmd);
        if (dispatchedSteps == 0U) {
            break;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    const auto warpDiag = world.latestPlanetDiagnostics;
    const double relief100y = warpDiag.maximumBedrockElevationMeters - warpDiag.minimumBedrockElevationMeters;
    const bool warpPhysicsOk =
        (warpDiag.minimumTemperatureKelvin < 400.0) &&
        (warpDiag.maximumTemperatureKelvin > 1400.0) &&
        (warpDiag.meanSolidFraction > 0.80) &&
        (warpDiag.totalAbsorbedSolarEnergyJoules > 1.0e23) &&
        (warpDiag.totalRadiogenicEnergyJoules > 1.0e23) &&
        (relief100y > 900.0) &&
        (std::abs(warpDiag.relativeMassDrift) < 1.0e-5) &&
        (std::abs(warpDiag.relativeEnergyBudgetDrift) < 1.0e-9) &&
        (std::abs(warpDiag.relativeCrustMantleMassDrift) < 1.0e-6);
    engine.shutdown();
    if (!warpPhysicsOk) {
        std::fprintf(
            stderr,
            "[test-fast] FAILED (+100y GPU physics): T=%.1f..%.1f solid=%.2f relief=%.1f mDrift=%.2e eDrift=%.2e cmDrift=%.2e\n",
            warpDiag.minimumTemperatureKelvin, warpDiag.maximumTemperatureKelvin,
            warpDiag.meanSolidFraction, relief100y,
            warpDiag.relativeMassDrift, warpDiag.relativeEnergyBudgetDrift, warpDiag.relativeCrustMantleMassDrift
        );
        return false;
    }

    // 4. Direct GPU #95/#112 crust cap (34,900 -> <=35,000 m), over-cap (37,361.49 m), and remelt felsic closure.
    {
        engine::world::SimulationWorldState capWorld = engine::world::createInitialSimulationWorld(95ULL);
        capWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        capWorld.initialPlanetState = planet::initializePlanetState(capWorld.planetGrid, capWorld.planetConfiguration);
        const auto& cfg = capWorld.planetConfiguration.interiorConfiguration;
        const auto mat = capWorld.initialPlanetState.primaryFluidMaterial;
        const double upperRef = interior::computeUpperMantleInitialReferenceTemperatureKelvin(cfg);
        const double upperDelta1850 = 1850.0 - cfg.initialMantlePotentialTemperatureKelvin;
        auto setCol = [&](std::uint32_t idx, double hM, double f, double surfT, double lidM) {
            const double rho = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f);
            const double mC = hM * rho;
            const double theta = material::computeSpecificEnthalpyEquivalentKelvin(surfT, mat);
            const auto eq = material::equilibratePhaseFromEnthalpy(theta, mat);
            capWorld.initialPlanetState.depthTemperatureProduct[idx] = capWorld.initialPlanetState.fluidDepthMeters[idx] * theta;
            capWorld.initialPlanetState.temperatureKelvin[idx] = eq.temperatureKelvin;
            capWorld.initialPlanetState.solidFraction[idx] = eq.solidFraction;
            capWorld.initialPlanetState.crustThicknessMeters[idx] = lidM;
            capWorld.initialPlanetState.mantleTemperatureDeltaKelvin[idx] = upperDelta1850;
            capWorld.initialPlanetState.chemicalCrustThicknessMeters[idx] = hM;
            capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[idx] = mC;
            capWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[idx] = -mC;
            capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[idx] = -(mC * f);
            capWorld.initialPlanetState.crustFelsicFraction[idx] = f;
            capWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[idx] = rho;
            capWorld.initialPlanetState.lithosphereThicknessMeters[idx] =
                interior::computeMechanicalLithosphereThicknessMeters(cfg, lidM, hM, eq.temperatureKelvin, upperRef);
        };
        setCol(0U, 34995.0, 0.85, 400.0, 200.0);
        setCol(1U, 37361.49, 0.85, 400.0, 70000.0);
        setCol(2U, 6000.0, 0.75, 2050.0, 0.0);
        capWorld.currentPlanetState = capWorld.initialPlanetState;
        const double initFels2 = capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[2];

        render::simulation::GpuSimulationEngine capEngine;
        if (!capEngine.initialize(graphicsDevice, capWorld)) {
            return false;
        }
        engine::world::switchActiveViewMode(capWorld, engine::camera::ViewMode::OrbitalGlobe);
        for (int s = 0; s < 2; ++s) {
            engine::world::queueOrbitalTimeWarpDuration(capWorld, 10.0 * 86400.0);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            capEngine.dispatchOrbitalTimeWarpBudget(cmd, capWorld, 64U);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = capEngine.syncCurrentPlanetStateBlocking(capWorld);
        capEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& st = capWorld.currentPlanetState;
        const double mErr0 = std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[0] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[0]) /
                             std::max(st.chemicalCrustMassKilogramsPerSquareMeter[0], 1.0);
        const double mErr1 = std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[1] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[1]) /
                             std::max(st.chemicalCrustMassKilogramsPerSquareMeter[1], 1.0);
        const double fErr2 = std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[2] * st.crustFelsicFraction[2] +
                                      st.mantleFelsicMassDeltaKilogramsPerSquareMeter[2]) /
                             std::max(std::abs(initFels2), 1.0);
        const double felsRet2 = st.mantleFelsicMassDeltaKilogramsPerSquareMeter[2] - initFels2;
        if (st.chemicalCrustThicknessMeters[0] > 35000.01 ||
            std::abs(st.chemicalCrustThicknessMeters[1] - 37361.49) > 0.25 ||
            mErr0 > 1.0e-5 || mErr1 > 1.0e-5 || fErr2 > 1.0e-5 || felsRet2 <= 10.0) {
            std::fprintf(
                stderr,
                "[test-fast] FAILED (#95 GPU cap/overcap/remelt): h0=%.2f h1=%.2f mErr=%.2e/%.2e fErr2=%.2e ret=%.1f\n",
                st.chemicalCrustThicknessMeters[0], st.chemicalCrustThicknessMeters[1], mErr0, mErr1, fErr2, felsRet2
            );
            return false;
        }
    }

    // 5. Player locomotion & GPU 8-pt capsule collision / 1-voxel cliff / teleport (#110, ~0.9 s).
    if (!verifyPlayerLocomotionAndCollision110(graphicsDevice)) {
        return false;
    }

    // 6. Production GPU pass-plan parity across toggle combinations & missing-equilibration rejection (#136).
    if (!verifyProductionPassPlanContracts136(graphicsDevice)) {
        return false;
    }

    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - suiteStartTime).count();
    std::printf(
        "[test-fast] PASS (%.2f s): live(dM=%+.2e dE=%+.2e) | +100y(T=%.0f..%.0fK relief=%.0fm dE=%+.2e cmDrift=%+.2e) | #72/#73/#77/#79/#95/#106/#107/#110=PASS\n",
        elapsedMilliseconds * 1.0e-3,
        liveDiag.relativeMassDrift, liveDiag.relativeEnergyBudgetDrift,
        warpDiag.minimumTemperatureKelvin, warpDiag.maximumTemperatureKelvin,
        relief100y, warpDiag.relativeEnergyBudgetDrift, warpDiag.relativeCrustMantleMassDrift
    );
    return true;
}

} // namespace derivean::application::test
