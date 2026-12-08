#include "clock/warp/WarpClockChecks.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include "device/service/GraphicsDevice.hpp"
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
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::warp {

bool verifyPlanetLiveClockAtGeologicalAges(const render::device::GraphicsDevice& graphicsDevice) {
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

        // Select a planet cell 60 degrees west of the subsolar meridian at this epoch so the site is
        // in mid-morning sunlight where solar zenith angle changes smoothly on every 1/60 s tick.
        const time::SimulationClock startClock = engine::world::readWorldSimulationClock(worldState);
        const auto startAstronomy = astronomy::evaluatePlanetaryAstronomy(
            worldState.planetConfiguration.astronomyConfiguration, startClock
        );
        const double morningLongitudeWestRadians = startAstronomy.wrappedSubsolarWestAngleRadians + (std::numbers::pi / 3.0);
        const math::Vector3Double morningDirection = math::normalizeVector(math::Vector3Double{
            std::cos(morningLongitudeWestRadians),
            0.0,
            std::sin(morningLongitudeWestRadians),
        });
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }

        auto previousAstronomy = startAstronomy;
        double accumulatedAzimuthSweepRadians = 0.0;
        bool allTicksMonotonic = true;
        double firstTickGpuShortwaveFluxWattsPerSquareMeter = 0.0;
        const std::uint32_t morningCellIndex = sphere::locateVoronoiCell(worldState.planetGrid, morningDirection);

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
                    false
                );
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            simulationEngine.pollCompletedReadbacks(worldState, true);
            return fence != nullptr;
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

    return true;
}

} // namespace derivean::application::test::clock::warp
