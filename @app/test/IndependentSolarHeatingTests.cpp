// Cohesive GPU contract for independent radiation switches, shortwave-only phase feedback and saturation, and their A/B and surface HUD reporting (309 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "AblationExperimentRunner.hpp"
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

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
    double surfaceHeatKelvinMeters = 0.0;
    double surfaceBoundaryKelvinMeters = 0.0;
    double surfaceSpecificEnthalpyKelvin = 0.0;
    double surfaceThermalColumnDepthMeters = 0.0;
    double surfaceTemperatureRateKelvinPerSecond = 0.0;
    double energyDrift = 0.0;
};

bool sampleRadiation(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    RadiativeSample& sample
) {
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
    if (!simulationEngine.downloadActiveSurfaceStates(surfaceStates) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        std::fprintf(stderr, "[test-gpu] #143 GPU radiation readback failed: %s\n", SDL_GetError());
        return false;
    }
    using namespace engine::gpu;
    const auto& center = surfaceStates[gpuSurfaceDomainHalfDimension * (gpuSurfaceDomainDimension + 1U)];
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    sample.solarJoules = diagnostics.totalAbsorbedSolarEnergyJoules;
    sample.longwaveJoules = diagnostics.totalRadiatedEnergyJoules;
    sample.solarPowerWatts = diagnostics.instantaneousAbsorbedSolarPowerWatts;
    sample.longwavePowerWatts = diagnostics.instantaneousRadiatedPowerWatts;
    sample.surfaceHeatKelvinMeters = static_cast<double>(center.depthTemperatureProduct) + center.depthTemperatureProductLow;
    sample.surfaceBoundaryKelvinMeters = static_cast<double>(center.cumulativeRadiatedDepthTemperature) +
        center.cumulativeRadiatedDepthTemperatureLow;
    sample.surfaceSpecificEnthalpyKelvin = sample.surfaceHeatKelvinMeters / center.fluidDepthMeters;
    sample.surfaceThermalColumnDepthMeters = center.thermalColumnDepthMeters;
    sample.surfaceTemperatureRateKelvinPerSecond = center.temperatureRateKelvinPerSecond;
    sample.energyDrift = diagnostics.relativeEnergyBudgetDrift;
    return true;
}

bool verifySurfaceLongwaveInspection(
    engine::world::SimulationWorldState& worldState,
    const engine::gpu::GpuSurfaceProbeResult& probe
) {
    constexpr float viewportAspectRatio = 16.0f / 9.0f;
    const auto localSample = engine::world::buildFrameDiagnosticReport(
        worldState, probe, viewportAspectRatio, 0.5f, 0.5f, 60.0
    ).inspectedVoxelColumn;

    // At 60 km the crosshair uses the planetary horizon beyond the local domains.
    const auto initialCameraState = worldState.cameraState;
    worldState.cameraState.surfacePositionMeters = glm::vec3{0.0f, 60'000.0f, 0.0f};
    worldState.cameraState.surfacePitchRadians = -0.75f;
    const auto horizonSample = engine::world::buildFrameDiagnosticReport(
        worldState, {}, viewportAspectRatio, 0.5f, 0.5f, 60.0
    ).inspectedVoxelColumn;
    worldState.cameraState = initialCameraState;

    const bool longwaveEnabled = worldState.planetConfiguration.enableRadiativeCoolingToSpace;
    const double planetFlux = worldState.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter.at(
        worldState.surfaceAnchor.hostingPlanetCellIndex
    );
    const double localFlux = localSample.outgoingLongwaveFluxWattsPerSquareMeter;
    const double horizonFlux = horizonSample.outgoingLongwaveFluxWattsPerSquareMeter;
    // The uniform fixture has evolved for one live tick. Allow for FP32 readback and
    // the small temperature differences due to spatially varying insolation during that tick.
    constexpr double fluxToleranceWattsPerSquareMeter = 0.02;
    const bool fluxesMatch = longwaveEnabled
        ? planetFlux > 0.0 && std::abs(localFlux - planetFlux) <= fluxToleranceWattsPerSquareMeter &&
          std::abs(horizonFlux - planetFlux) <= fluxToleranceWattsPerSquareMeter
        : planetFlux == 0.0 && localFlux == 0.0 && horizonFlux == 0.0;
    const bool localHit = probe.hasCrosshairRaySample && probe.hitFoundFlag > 0.5f && localSample.hasValidHit;
    const bool passed = localHit && horizonSample.hasValidHit && fluxesMatch;
    std::printf(
        "[test-gpu] #231 inspected longwave (W/m^2): solar=%d longwave=%d gpu=%.6f local=%.6f horizon=%.6f hits=%d/%d (%s)\n",
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation, longwaveEnabled,
        planetFlux, localFlux, horizonFlux, localHit, horizonSample.hasValidHit, passed ? "PASS" : "FAIL"
    );
    return passed;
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
    const auto midday = simulation::astronomy::evaluatePlanetaryAstronomy(orbit, jumpSeconds / 2.0);
    worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, midday.sunDirectionUnit);
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);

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
                commandBuffer, worldState, elapsedSeconds, glm::vec3{0.0f, 20.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        } else {
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, jumpSeconds);
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr || !sampleRadiation(simulationEngine, worldState, samples[sampleIndex])) {
            return false;
        }
        if (sampleIndex == 1U && fixture == SolarHeatingFixture::UniformRock) {
            simulationEngine.pollCompletedReadbacks(worldState, true);
            if (!verifySurfaceLongwaveInspection(worldState, simulationEngine.latestProbeResult())) {
                return false;
            }
        }
    }
    return true;
}

bool verifySolarOnlyOpticalTransition(const render::device::GraphicsDevice& graphicsDevice) {
    std::array<RadiativeSample, 3> samples{};
    if (!runRadiativeCombination(graphicsDevice, true, false, SolarHeatingFixture::MeltingWater, samples)) {
        return false;
    }
    const auto& beforeJump = samples[1];
    using namespace simulation::material;
    const auto water = getMaterialProperties(MaterialIdentifier::Water);
    const auto ice = getMaterialProperties(resolveSolidPhaseMaterialIdentifier(MaterialIdentifier::Water));
    const double columnHeatCapacity = water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin * beforeJump.surfaceThermalColumnDepthMeters;
    const double solidHeatingRate = meltingFixtureIrradianceWattsPerSquareMeter *
        (1.0 - computeSurfaceSolarAlbedo(ice)) / columnHeatCapacity;
    const double liquidHeatingRate = meltingFixtureIrradianceWattsPerSquareMeter *
        (1.0 - computeSurfaceSolarAlbedo(water)) / columnHeatCapacity;
    const double lockupEnthalpy = computeLockupSpecificEnthalpyEquivalentKelvin(MaterialIdentifier::Water);
    const double timeToLockupSeconds = (lockupEnthalpy - beforeJump.surfaceSpecificEnthalpyKelvin) / solidHeatingRate;
    const double expectedEnthalpy = lockupEnthalpy + (jumpSeconds - timeToLockupSeconds) * liquidHeatingRate;
    const double actualEnthalpy = samples.back().surfaceSpecificEnthalpyKelvin;
    // Compare the analytical constant incident-flux case away from the enthalpy cap. The tolerance
    // covers the test's finite solar motion and float material parameters without masking fixed-albedo heating.
    const bool passed = timeToLockupSeconds > 0.0 && timeToLockupSeconds < jumpSeconds &&
        std::abs(actualEnthalpy - expectedEnthalpy) < 0.01 && samples.back().longwaveJoules == 0.0;
    std::printf("[test-gpu] #143 solar-only ice albedo transition: %s | lockup at %.1f s | local enthalpy %.5f K (analytic %.5f K)\n",
        passed ? "PASS" : "FAIL", timeToLockupSeconds, actualEnthalpy, expectedEnthalpy);
    return passed;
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
            const double surfaceHeat = after.surfaceHeatKelvinMeters - before.surfaceHeatKelvinMeters;
            const double surfaceBoundary = after.surfaceBoundaryKelvinMeters - before.surfaceBoundaryKelvinMeters;
            const bool solarMatches = solarEnabled ? solarJoules > 0.0 && after.solarPowerWatts > 0.0
                                                   : solarJoules == 0.0 && after.solarPowerWatts == 0.0;
            const bool longwaveMatches = longwaveEnabled ? longwaveJoules > 0.0 && after.longwavePowerWatts > 0.0
                                                         : longwaveJoules == 0.0 && after.longwavePowerWatts == 0.0;
            const bool localDirectionMatches = longwaveEnabled ? surfaceHeat < 0.0 && surfaceBoundary > 0.0
                : (solarEnabled ? surfaceHeat > 0.0 && surfaceBoundary < 0.0
                                : surfaceHeat == 0.0 && surfaceBoundary == 0.0);
            if (!solarMatches || !longwaveMatches || !localDirectionMatches ||
                std::abs(surfaceHeat + surfaceBoundary) > 1.0e-7 + 1.0e-4 * std::abs(surfaceBoundary) ||
                !std::isfinite(after.energyDrift) || std::abs(after.energyDrift) > 1.0e-8) {
                std::fprintf(stderr, "[test-gpu] FAILED (#143 solar=%d longwave=%d step=%zu): solar=%+.6e J longwave=%+.6e J localHeat=%+.6e localLedger=%+.6e drift=%+.3e\n",
                    solarEnabled, longwaveEnabled, stepIndex, solarJoules, longwaveJoules,
                    surfaceHeat, surfaceBoundary, after.energyDrift);
                return false;
            }
        }
    }

    for (std::size_t stepIndex = 1U; stepIndex < combinations[2].size(); ++stepIndex) {
        const auto stepLocalHeat = [stepIndex](const auto& samples) {
            return samples[stepIndex].surfaceHeatKelvinMeters - samples[stepIndex - 1U].surfaceHeatKelvinMeters;
        };
        if (!(stepLocalHeat(combinations[3]) > stepLocalHeat(combinations[2]))) {
            std::fprintf(stderr, "[test-gpu] FAILED (#143): solar heat did not offset longwave cooling in D0\n");
            return false;
        }
    }

    std::array<RadiativeSample, 3> cappedSolar{};
    if (!runRadiativeCombination(graphicsDevice, true, false, SolarHeatingFixture::RockAtTemperatureCap, cappedSolar) ||
        cappedSolar.back().longwaveJoules != 0.0 ||
        cappedSolar.back().solarJoules > 1.0e-4 * combinations[1].back().solarJoules ||
        cappedSolar[1].solarPowerWatts > 1.0e-4 * combinations[1][1].solarPowerWatts ||
        cappedSolar[2].solarPowerWatts > 1.0e-4 * combinations[1][2].solarPowerWatts ||
        std::abs(cappedSolar[2].surfaceTemperatureRateKelvinPerSecond) >
            1.0e-4 * std::abs(combinations[1][2].surfaceTemperatureRateKelvinPerSecond) ||
        !std::isfinite(cappedSolar.back().energyDrift) || std::abs(cappedSolar.back().energyDrift) > 1.0e-8) {
        std::fprintf(stderr, "[test-gpu] FAILED (#143): rejected solar heat at the cap entered a thermal ledger\n");
        return false;
    }

    if (!verifySolarOnlyOpticalTransition(graphicsDevice)) {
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
