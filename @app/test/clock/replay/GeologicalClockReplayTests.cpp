// The complete warp, live resume, and replay sequence carries one split clock through submission rollback and bit-exact replay (490 lines).
#include "clock/replay/ReplayClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "time/type/SimulationClock.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::replay {

bool verifyGeologicalClockLiveResumeAndReplay132(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    constexpr double kCanonicalJulianYearSeconds = 365.25 * 86400.0;
    constexpr double kCanonicalMicroStepSeconds = engine::world::kCanonicalMicroStepSeconds;
    constexpr double kTwoPiRadians = 2.0 * std::numbers::pi;

    auto wrapSignedAngleRadians = [&](double angleRadians) noexcept {
        double wrapped = std::remainder(angleRadians, kTwoPiRadians);
        if (wrapped <= -std::numbers::pi) {
            wrapped += kTwoPiRadians;
        } else if (wrapped > std::numbers::pi) {
            wrapped -= kTwoPiRadians;
        }
        return wrapped;
    };

    auto buildGeologicalClockWorld = []() {
        engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(132ULL);
        worldState.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        worldState.planetConfiguration.referenceFluidDepthMeters = 50.0;
        worldState.planetConfiguration.initialMeanTemperatureKelvin = 285.0;
        worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = true;
        worldState.planetConfiguration.enableRadiativeCoolingToSpace = true;
        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        worldState.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        worldState.initialPlanetState =
            planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);
        worldState.currentPlanetState = worldState.initialPlanetState;
        return worldState;
    };

    // Part 1: 60 canonical 1/60 s live desktop ticks after t = 0, 1 My, 9 My (>= 2^48 s), and 4.5 Gyr.
    // Verifies exact 1.0000 s clock advance, GPU planet readback & diagnostics clock stamps, monotonic
    // westward solar azimuth progression, and GPU shortwave insolation response at every epoch (#132).
    struct GeologicalEpochProbe {
        const char* label;
        double epochSeconds;
    };
    const std::array<GeologicalEpochProbe, 4> epochProbes = {{
        {"0y", 0.0},
        {"1My", 1.0e6 * kCanonicalJulianYearSeconds},
        {"9My", 9.0e6 * kCanonicalJulianYearSeconds},
        {"4.5Gyr", 4.5e9 * kCanonicalJulianYearSeconds},
    }};

    for (const GeologicalEpochProbe& epochProbe : epochProbes) {
        engine::world::SimulationWorldState worldState = buildGeologicalClockWorld();
        engine::world::setWorldSimulationClockSeconds(worldState, epochProbe.epochSeconds, 0.0);
        worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
        worldState.initialPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
        worldState.currentPlanetState.elapsedSimulationClock = worldState.initialPlanetState.elapsedSimulationClock;
        worldState.currentPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;

        // Place the surface anchor 60 degrees west of the subsolar meridian at this epoch so the site is
        // in mid-morning sunlight where solar zenith angle changes smoothly on every 1/60 s tick.
        const time::SimulationClock startClock = engine::world::readWorldSimulationClock(worldState);
        const auto startAstronomy = astronomy::evaluatePlanetaryAstronomy(
            worldState.planetConfiguration.astronomyConfiguration, startClock
        );
        const double anchorWestAngleRadians = startAstronomy.wrappedSubsolarWestAngleRadians + (std::numbers::pi / 3.0);
        const math::Vector3Double sunlitAnchorDirection = math::normalizeVector(math::Vector3Double{
            std::cos(anchorWestAngleRadians),
            0.0,
            std::sin(anchorWestAngleRadians),
        });
        worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            worldState.planetGrid, sunlitAnchorDirection
        );

        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }

        auto previousAstronomy = startAstronomy;
        double accumulatedAzimuthSweepRadians = 0.0;
        bool allTicksMonotonic = true;
        double firstTickGpuShortwaveFluxWattsPerSquareMeter = 0.0;
        const std::uint32_t morningCellIndex = worldState.surfaceAnchor.hostingPlanetCellIndex;

        auto dispatchLiveTickRange = [&](int beginTickIndex, int endTickIndex) -> bool {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            for (int tickIndex = beginTickIndex; tickIndex < endTickIndex; ++tickIndex) {
                const time::SimulationClock tickBeforeClock = engine::world::readWorldSimulationClock(worldState);
                engine::world::advanceWorldSimulationClock(worldState, kCanonicalMicroStepSeconds);
                worldState.completedSimulationSteps += 1ULL;
                const time::SimulationClock tickAfterClock = engine::world::readWorldSimulationClock(worldState);
                const double tickAdvanceSeconds =
                    time::computeSimulationClockDifferenceSeconds(tickAfterClock, tickBeforeClock);
                if (std::abs(tickAdvanceSeconds - kCanonicalMicroStepSeconds) > 1.0e-13) {
                    allTicksMonotonic = false;
                }
                const auto tickAstronomy = astronomy::evaluatePlanetaryAstronomy(
                    worldState.planetConfiguration.astronomyConfiguration, tickAfterClock
                );
                const double previousAzimuthRadians = std::atan2(
                    previousAstronomy.sunDirectionUnit.coordinateZ,
                    previousAstronomy.sunDirectionUnit.coordinateX
                );
                const double currentAzimuthRadians = std::atan2(
                    tickAstronomy.sunDirectionUnit.coordinateZ,
                    tickAstronomy.sunDirectionUnit.coordinateX
                );
                const double azimuthStepRadians =
                    wrapSignedAngleRadians(currentAzimuthRadians - previousAzimuthRadians);
                if (azimuthStepRadians <= 0.0) {
                    allTicksMonotonic = false;
                }
                accumulatedAzimuthSweepRadians += azimuthStepRadians;
                previousAstronomy = tickAstronomy;

                simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            simulationEngine.pollCompletedReadbacks(worldState, true);
            return true;
        };

        if (!dispatchLiveTickRange(0, 1) || !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
            simulationEngine.shutdown();
            return false;
        }
        firstTickGpuShortwaveFluxWattsPerSquareMeter =
            worldState.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter[morningCellIndex];

        if (!dispatchLiveTickRange(1, 60) || !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
            simulationEngine.shutdown();
            return false;
        }
        const double finalTickGpuShortwaveFluxWattsPerSquareMeter =
            worldState.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter[morningCellIndex];
        simulationEngine.shutdown();

        const double worldDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(worldState), startClock
        );
        const double planetReadbackDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            worldState.currentPlanetState.elapsedSimulationClock, startClock
        );
        const double diagnosticsDeltaSeconds = time::computeSimulationClockDifferenceSeconds(
            worldState.latestPlanetDiagnostics.elapsedSimulationClock, startClock
        );
        const auto expectedOneSecondArc = astronomy::computeSolarIntervalArcParameters(
            worldState.planetConfiguration.astronomyConfiguration, startClock, 1.0
        );
        const double azimuthRelativeError =
            std::abs(accumulatedAzimuthSweepRadians - expectedOneSecondArc.totalDeltaHourAngleRadians) /
            expectedOneSecondArc.totalDeltaHourAngleRadians;
        const double planetSunAngularErrorRadians = std::acos(std::clamp(
            math::computeDotProduct(
                worldState.latestPlanetDiagnostics.sunDirectionUnit,
                previousAstronomy.sunDirectionUnit
            ),
            -1.0,
            1.0
        ));
        const double gpuShortwaveFluxDeltaWattsPerSquareMeter =
            finalTickGpuShortwaveFluxWattsPerSquareMeter - firstTickGpuShortwaveFluxWattsPerSquareMeter;

        std::printf(
            "[test-gpu] #132 live 60x(1/60s) @ %s: worldDt=%.9f s gpuReadbackDt=%.9f s diagDt=%.9f s azimuthSweep=%.6e rad (relErr=%.2e) gpuShortwaveDelta=%+.5f W/m^2 sunErr=%.2e rad\n",
            epochProbe.label,
            worldDeltaSeconds,
            planetReadbackDeltaSeconds,
            diagnosticsDeltaSeconds,
            accumulatedAzimuthSweepRadians,
            azimuthRelativeError,
            gpuShortwaveFluxDeltaWattsPerSquareMeter,
            planetSunAngularErrorRadians
        );

        if (!allTicksMonotonic ||
            std::abs(worldDeltaSeconds - 1.0) > 1.0e-12 ||
            std::abs(planetReadbackDeltaSeconds - 1.0) > 1.0e-12 ||
            std::abs(diagnosticsDeltaSeconds - 1.0) > 1.0e-12 ||
            azimuthRelativeError > 1.0e-5 ||
            gpuShortwaveFluxDeltaWattsPerSquareMeter <= 0.0 ||
            planetSunAngularErrorRadians > 1.0e-12) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 live 60x(1/60s) @ %s): monotonic=%d worldDt=%.12f readbackDt=%.12f diagDt=%.12f azRelErr=%.3e swDelta=%.6f sunErr=%.3e\n",
                epochProbe.label,
                allTicksMonotonic ? 1 : 0,
                worldDeltaSeconds,
                planetReadbackDeltaSeconds,
                diagnosticsDeltaSeconds,
                azimuthRelativeError,
                gpuShortwaveFluxDeltaWattsPerSquareMeter,
                planetSunAngularErrorRadians
            );
            return false;
        }
    }

    // Part 2: Real GPU orbital geological warp past 9 My -> return to 1x -> same-backend Path B evicted
    // surface replay bit-exactness (0/1,048,576 differing surface cells & 0 differing ledger bytes) + rollback check (#132).
    {
        constexpr double kNineMegayearsSeconds = 9.0e6 * kCanonicalJulianYearSeconds;
        constexpr double kOneKiloyearSeconds = 1000.0 * kCanonicalJulianYearSeconds;
        const math::Vector3Double siteADirection = math::normalizeVector(math::Vector3Double{0.82, 0.25, 0.51});
        const std::array<math::Vector3Double, 4> evictionSiteDirections = {
            math::normalizeVector(math::Vector3Double{-0.90, 0.10, 0.42}),
            math::normalizeVector(math::Vector3Double{0.10, 0.85, -0.52}),
            math::normalizeVector(math::Vector3Double{0.15, -0.82, 0.55}),
            math::normalizeVector(math::Vector3Double{-0.25, -0.20, -0.95}),
        };

        auto prepareWarpedWorldAtSiteA = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine
        ) -> bool {
            worldState = buildGeologicalClockWorld();
            engine::world::setWorldSimulationClockSeconds(worldState, kNineMegayearsSeconds, 0.0);
            worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
            worldState.initialPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
            worldState.currentPlanetState.elapsedSimulationClock = worldState.initialPlanetState.elapsedSimulationClock;
            worldState.currentPlanetState.elapsedTimeSeconds = worldState.elapsedSimulationSeconds;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            // Execute a real +1 ky GPU orbital geological warp step past 9 My, then return explicitly to live 1x.
            engine::world::queueOrbitalTimeWarpDuration(worldState, kOneKiloyearSeconds);
            {
                SDL_GPUCommandBuffer* warpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (warpCommandBuffer == nullptr) {
                    return false;
                }
                const std::uint32_t executedWarpSteps =
                    simulationEngine.dispatchOrbitalTimeWarpBudget(warpCommandBuffer, worldState, kCanonicalMicroStepSeconds, 32U);
                SDL_GPUFence* warpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(warpCommandBuffer);
                simulationEngine.trackSubmittedFence(warpFence, false, &worldState);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                simulationEngine.pollCompletedReadbacks(worldState, true);
                if (executedWarpSteps != 1U) {
                    return false;
                }
            }
            engine::world::setOrbitalWarpRate(worldState, 0.0);
            engine::world::landAtPlanetDirection(worldState, siteADirection);
            simulationEngine.preparePendingSurfaceTransition(worldState);
            return worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
                   !worldState.pendingSurfaceTransition.isReplayInProgress;
        };

        auto runLiveTicksBatch = [&](
            engine::world::SimulationWorldState& worldState,
            render::simulation::GpuSimulationEngine& simulationEngine,
            int tickCount
        ) -> bool {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            for (int tickIndex = 0; tickIndex < tickCount; ++tickIndex) {
                engine::world::advanceWorldSimulationClock(worldState, kCanonicalMicroStepSeconds);
                worldState.completedSimulationSteps += 1ULL;
                simulationEngine.dispatchFrameSimulation(
                    commandBuffer,
                    worldState,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &worldState);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            simulationEngine.pollCompletedReadbacks(worldState, true);
            return true;
        };

        engine::world::SimulationWorldState controlWorld{};
        engine::world::SimulationWorldState replayWorld{};
        render::simulation::GpuSimulationEngine controlEngine;
        render::simulation::GpuSimulationEngine replayEngine;
        if (!prepareWarpedWorldAtSiteA(controlWorld, controlEngine) ||
            !prepareWarpedWorldAtSiteA(replayWorld, replayEngine)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }
        const time::SimulationClock postWarpClock = engine::world::readWorldSimulationClock(controlWorld);

        // Control stays on Site A for 120 canonical 1/60 s ticks (2.0 s).
        if (!runLiveTicksBatch(controlWorld, controlEngine, 60) ||
            !runLiveTicksBatch(controlWorld, controlEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }

        // Replay runs 60 ticks on Site A, visits 4 distant sites to evict Site A from the 4-slot hot RAM LRU
        // cache, runs 60 ticks while away, then returns to Site A to trigger full Path B GPU replay.
        if (!runLiveTicksBatch(replayWorld, replayEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }
        for (const math::Vector3Double& evictionDirection : evictionSiteDirections) {
            engine::world::landAtPlanetDirection(replayWorld, evictionDirection);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
        }
        if (!runLiveTicksBatch(replayWorld, replayEngine, 60)) {
            controlEngine.shutdown();
            replayEngine.shutdown();
            return false;
        }

        replayWorld.isSimulationPaused = true;
        engine::world::landAtPlanetDirection(replayWorld, siteADirection);
        replayEngine.preparePendingSurfaceTransition(replayWorld);
        int replayFrameBudgetGuard = 0;
        while ((replayWorld.pendingSurfaceTransition.isReplayInProgress ||
                replayWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) &&
               replayFrameBudgetGuard < 200) {
            SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (replayCommandBuffer == nullptr) {
                controlEngine.shutdown();
                replayEngine.shutdown();
                return false;
            }
            replayEngine.dispatchFrameSimulation(
                replayCommandBuffer,
                replayWorld,
                0.0,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_GPUFence* replayFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
            replayEngine.trackSubmittedFence(replayFence, false, &replayWorld);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            replayEngine.pollCompletedReadbacks(replayWorld, true);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
            ++replayFrameBudgetGuard;
        }

        std::vector<engine::gpu::GpuSurfaceCellState> controlSurfaceStates;
        std::vector<engine::gpu::GpuSurfaceCellState> replaySurfaceStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> controlLedger{};
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> replayLedger{};
        const bool downloadedBoth =
            replayWorld.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
            !replayWorld.pendingSurfaceTransition.isReplayInProgress &&
            controlEngine.downloadActiveSurfaceStates(controlSurfaceStates) &&
            replayEngine.downloadActiveSurfaceStates(replaySurfaceStates) &&
            controlEngine.downloadSurfaceBoundaryLedger(controlLedger) &&
            replayEngine.downloadSurfaceBoundaryLedger(replayLedger);

        // Verify cancelled-submission rollback at 9 My preserves exact split SimulationClock (no sub-second loss).
        const time::SimulationClock preRollbackClock = engine::world::readWorldSimulationClock(controlWorld);
        const std::uint64_t preRollbackStepCount = controlWorld.completedSimulationSteps;
        {
            SDL_GPUCommandBuffer* cancelledCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (cancelledCommandBuffer != nullptr) {
                engine::world::advanceWorldSimulationClock(controlWorld, kCanonicalMicroStepSeconds);
                controlWorld.completedSimulationSteps += 1ULL;
                controlEngine.dispatchFrameSimulation(
                    cancelledCommandBuffer,
                    controlWorld,
                    kCanonicalMicroStepSeconds,
                    glm::vec3{0.0f, 2.0f, 0.0f},
                    glm::vec3{0.0f, -1.0f, 0.0f},
                    false
                );
                SDL_CancelGPUCommandBuffer(cancelledCommandBuffer);
                controlEngine.trackSubmittedFence(nullptr, false, &controlWorld);
            }
        }
        const time::SimulationClock postRollbackClock = engine::world::readWorldSimulationClock(controlWorld);
        const bool rollbackClockExact =
            time::areSimulationClocksEqual(postRollbackClock, preRollbackClock) &&
            controlWorld.completedSimulationSteps == preRollbackStepCount;

        controlEngine.shutdown();
        replayEngine.shutdown();
        if (!downloadedBoth || controlSurfaceStates.size() != replaySurfaceStates.size()) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 post-warp Path B replay did not complete): frames=%d viewMode=%d\n",
                replayFrameBudgetGuard,
                static_cast<int>(replayWorld.activeViewMode)
            );
            return false;
        }

        std::size_t differingCellCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < controlSurfaceStates.size(); ++cellIndex) {
            if (std::memcmp(
                    &controlSurfaceStates[cellIndex],
                    &replaySurfaceStates[cellIndex],
                    sizeof(engine::gpu::GpuSurfaceCellState)
                ) != 0) {
                ++differingCellCount;
            }
        }
        const bool ledgerBitIdentical =
            std::memcmp(controlLedger.data(), replayLedger.data(), sizeof(controlLedger)) == 0;
        const double controlElapsedSinceWarpSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(controlWorld), postWarpClock
        );
        const double replayElapsedSinceWarpSeconds = time::computeSimulationClockDifferenceSeconds(
            engine::world::readWorldSimulationClock(replayWorld), postWarpClock
        );

        std::printf(
            "[test-gpu] #132 post-9My warp -> 1x Path B evicted replay: frames=%d dt=(%.9f vs %.9f s) diffCells=%zu/%zu ledgerExact=%d rollbackExact=%d\n",
            replayFrameBudgetGuard,
            controlElapsedSinceWarpSeconds,
            replayElapsedSinceWarpSeconds,
            differingCellCount,
            controlSurfaceStates.size(),
            ledgerBitIdentical ? 1 : 0,
            rollbackClockExact ? 1 : 0
        );

        if (differingCellCount != 0U ||
            !ledgerBitIdentical ||
            !rollbackClockExact ||
            std::abs(controlElapsedSinceWarpSeconds - 2.0) > 1.0e-12 ||
            std::abs(replayElapsedSinceWarpSeconds - 2.0) > 1.0e-12) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#132 post-9My warp Path B replay bit-exactness): diffCells=%zu ledgerExact=%d rollbackExact=%d dt=(%.12f vs %.12f)\n",
                differingCellCount,
                ledgerBitIdentical ? 1 : 0,
                rollbackClockExact ? 1 : 0,
                controlElapsedSinceWarpSeconds,
                replayElapsedSinceWarpSeconds
            );
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::clock::replay
