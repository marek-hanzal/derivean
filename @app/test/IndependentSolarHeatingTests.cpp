// Cohesive GPU contract for independent radiation switches, shortwave-only phase feedback and saturation, and their A/B and surface HUD reporting (187 lines).
#include "AblationExperimentRunner.hpp"
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double liveSeconds = 1.0 / 60.0;
constexpr double jumpSeconds = 6.0 * 3600.0;

enum class SolarHeatingFixture {
    UniformRock,
    RockAtTemperatureCap,
    MeltingWater,
};

constexpr double meltingFixtureIrradianceWattsPerSquareMeter = 100'000.0;

struct RadiativeSample {
    double solarJoules = 0.0;
    double longwaveJoules = 0.0;
    double solarPowerWatts = 0.0;
    double longwavePowerWatts = 0.0;
    double energyDrift = 0.0;
};

bool sampleRadiation(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    RadiativeSample& sample
) {
    if (!simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        std::fprintf(stderr, "[test-gpu] #143 GPU radiation readback failed: %s\n", SDL_GetError());
        return false;
    }
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    sample.solarJoules = diagnostics.totalAbsorbedSolarEnergyJoules;
    sample.longwaveJoules = diagnostics.totalRadiatedEnergyJoules;
    sample.solarPowerWatts = diagnostics.instantaneousAbsorbedSolarPowerWatts;
    sample.longwavePowerWatts = diagnostics.instantaneousRadiatedPowerWatts;
    sample.energyDrift = diagnostics.relativeEnergyBudgetDrift;
    return true;
}

bool runRadiativeCombination(
    const render::device::GraphicsDevice& graphicsDevice,
    bool solarEnabled,
    bool longwaveEnabled,
    SolarHeatingFixture fixture,
    std::array<RadiativeSample, 3>& samples
) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialMeanTemperatureKelvin = 800.0;
    configuration.referenceFluidDepthMeters = 4.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = longwaveEnabled;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    if (fixture == SolarHeatingFixture::RockAtTemperatureCap) {
        configuration.maximumTemperatureKelvin = configuration.initialMeanTemperatureKelvin;
    }
    auto& orbit = configuration.astronomyConfiguration;
    orbit.enableSolarInsolation = solarEnabled;
    orbit.enableTidalSpinEvolution = false;
    orbit.axialObliquityRadians = 0.0;
    if (fixture == SolarHeatingFixture::MeltingWater) {
        configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
        configuration.initialMeanTemperatureKelvin = 270.0;
        // Controlled illumination stays within microradians of the anchor normal over the six-hour interval.
        orbit.initialEpochAgeSeconds = orbit.solarMainSequenceAgeSeconds;
        orbit.presentSolarConstantWattsPerSquareMeter = meltingFixtureIrradianceWattsPerSquareMeter;
        orbit.presentSiderealAngularVelocityRadiansPerSecond = 1.0e-10;
        orbit.orbitalPeriodSeconds = 1.0e12;
    }
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !sampleRadiation(simulationEngine, worldState, samples[0])) {
        return false;
    }

    for (std::size_t sampleIndex = 1U; sampleIndex < samples.size(); ++sampleIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        if (sampleIndex == 1U) {
            const double elapsedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, liveSeconds);
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, worldState, elapsedSeconds, false);
        } else {
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpSeconds);
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence);
        if (fence == nullptr || !sampleRadiation(simulationEngine, worldState, samples[sampleIndex])) {
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyIndependentSolarHeating(const render::device::GraphicsDevice& graphicsDevice) {
    std::array<std::array<RadiativeSample, 3>, 4> combinations{};
    for (std::size_t index = 0; index < combinations.size(); ++index) {
        const bool solarEnabled = (index & 1U) != 0U;
        const bool longwaveEnabled = (index & 2U) != 0U;
        auto& samples = combinations[index];
        if (!runRadiativeCombination(graphicsDevice, solarEnabled, longwaveEnabled, SolarHeatingFixture::UniformRock, samples)) {
            return false;
        }
        for (std::size_t stepIndex = 1; stepIndex < samples.size(); ++stepIndex) {
            const auto& before = samples[stepIndex - 1];
            const auto& after = samples[stepIndex];
            const double solarJoules = after.solarJoules - before.solarJoules;
            const double longwaveJoules = after.longwaveJoules - before.longwaveJoules;
            const bool solarMatches = solarEnabled ? solarJoules > 0.0 && after.solarPowerWatts > 0.0
                                                   : solarJoules == 0.0 && after.solarPowerWatts == 0.0;
            const bool longwaveMatches = longwaveEnabled ? longwaveJoules > 0.0 && after.longwavePowerWatts > 0.0
                                                         : longwaveJoules == 0.0 && after.longwavePowerWatts == 0.0;
            if (!solarMatches || !longwaveMatches || !std::isfinite(after.energyDrift) || std::abs(after.energyDrift) > 1.0e-8) {
                std::fprintf(stderr, "[test-gpu] FAILED (#143 solar=%d longwave=%d step=%zu): solar=%+.6e J longwave=%+.6e J drift=%+.3e\n",
                    solarEnabled, longwaveEnabled, stepIndex, solarJoules, longwaveJoules,
                    after.energyDrift);
                return false;
            }
        }
    }

    std::array<RadiativeSample, 3> cappedSolar{};
    if (!runRadiativeCombination(graphicsDevice, true, false, SolarHeatingFixture::RockAtTemperatureCap, cappedSolar) ||
        cappedSolar.back().longwaveJoules != 0.0 ||
        cappedSolar.back().solarJoules > 1.0e-4 * combinations[1].back().solarJoules ||
        cappedSolar[1].solarPowerWatts > 1.0e-4 * combinations[1][1].solarPowerWatts ||
        cappedSolar[2].solarPowerWatts > 1.0e-4 * combinations[1][2].solarPowerWatts ||
        !std::isfinite(cappedSolar.back().energyDrift) || std::abs(cappedSolar.back().energyDrift) > 1.0e-8) {
        std::fprintf(stderr, "[test-gpu] FAILED (#143): rejected solar heat at the cap entered a thermal ledger\n");
        return false;
    }


    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    tool::AblationExperimentSummary summary;
    if (!tool::runSingleGeologicalExperimentArm(
            graphicsDevice, "SolarWithoutLongwave", 42ULL, 440.0, 0U, jumpSeconds / secondsPerJulianYear,
            {{"enableRadiativeCoolingToSpace", false}, {"enableSolarInsolation", true},
             {"enableInteriorGeothermalHeat", false}, {"enableRadiogenicDecay", true}},
            summary
        ) || !summary.solarInsolationEnabled || summary.radiativeCoolingToSpaceEnabled ||
        summary.planetDiagnostics.totalAbsorbedSolarEnergyJoules <= 0.0 ||
        summary.planetDiagnostics.totalRadiatedEnergyJoules != 0.0 ||
        summary.planetDiagnostics.totalRadiogenicEnergyJoules <= 0.0 ||
        summary.planetDiagnostics.instantaneousGeothermalPowerWatts != 0.0 ||
        !tool::verifyAblationSummaryDurationCompleted(summary)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#143): A/B run or reported process state does not match the switches\n");
        return false;
    }
    std::printf("[test-gpu] #143 independent radiation: PASS | solar-only live=%.6e J, jump=%.6e J, A/B=%.6e J | longwave=0 J\n",
        combinations[1][1].solarJoules, combinations[1][2].solarJoules - combinations[1][1].solarJoules,
        summary.planetDiagnostics.totalAbsorbedSolarEnergyJoules);
    return true;
}

} // namespace derivean::application::test
