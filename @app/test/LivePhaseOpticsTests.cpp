// One radiation fixture crosses the optical phase threshold and compares the same transition across timestep subdivisions (253 lines).
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace derivean::application::test {
namespace {

using simulation::material::MaterialIdentifier;

constexpr std::uint64_t fixtureSeed = 42ULL;
constexpr double intervalSeconds = 1.0 / 60.0;
constexpr double columnDepthMeters = 0.01;

struct OpticalTransitionFixture {
    const char* name;
    double solarConstantWattsPerSquareMeter;
    double initialEnergyAboveLockupJoulesPerSquareMeter;
    MaterialIdentifier startingMaterial;
    MaterialIdentifier endingMaterial;
    bool exchangeLongwave = true;
};

struct ColumnRadiation {
    double absorbedJoulesPerSquareMeter = 0.0;
    double radiatedJoulesPerSquareMeter = 0.0;
    double meanAbsorbedWattsPerSquareMeter = 0.0;
    double finalOutgoingWattsPerSquareMeter = 0.0;
    double heatChangeJoulesPerSquareMeter = 0.0;
    MaterialIdentifier endingMaterial{};
};

bool runPlanetaryRadiation(
    const render::device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& initialWorldState,
    std::size_t cellIndex,
    std::size_t liveStepCount,
    double volumetricHeatCapacity,
    ColumnRadiation& result
) {
    auto worldState = engine::world::createInitialSimulationWorld(fixtureSeed);
    worldState.planetConfiguration = initialWorldState.planetConfiguration;
    worldState.initialPlanetState = initialWorldState.initialPlanetState;
    worldState.currentPlanetState = worldState.initialPlanetState;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    const bool runJump = liveStepCount == 0U;
    for (std::size_t stepIndex = 0; stepIndex < std::max(liveStepCount, std::size_t{1}); ++stepIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        if (runJump) {
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, intervalSeconds);
        } else {
            const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(
                worldState, intervalSeconds / static_cast<double>(liveStepCount)
            );
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, worldState, stepSeconds, glm::vec3{0.0f, 20.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(submittedFence, false, &worldState);
        if (submittedFence == nullptr) {
            return false;
        }
    }
    if (!simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }

    const auto& planet = worldState.currentPlanetState;
    result.absorbedJoulesPerSquareMeter = planet.cumulativeAbsorbedSolarDepthTemperature[cellIndex] * volumetricHeatCapacity;
    result.radiatedJoulesPerSquareMeter = planet.cumulativeRadiatedDepthTemperature[cellIndex] * volumetricHeatCapacity;
    result.meanAbsorbedWattsPerSquareMeter = planet.incomingShortwaveFluxWattsPerSquareMeter[cellIndex];
    result.finalOutgoingWattsPerSquareMeter = planet.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex];
    result.heatChangeJoulesPerSquareMeter =
        (planet.depthTemperatureProduct[cellIndex] - initialWorldState.initialPlanetState.depthTemperatureProduct[cellIndex]) *
        volumetricHeatCapacity;
    result.endingMaterial = planet.cellMaterialIdentifiers[cellIndex];
    return std::abs(planet.elapsedTimeSeconds - intervalSeconds) < 1.0e-9 &&
        std::abs(planet.fluidDepthMeters[cellIndex] - columnDepthMeters) < 1.0e-8;
}

bool verifyOpticalTransition(
    const render::device::GraphicsDevice& graphicsDevice,
    const OpticalTransitionFixture& fixture
) {
    using namespace simulation::material;
    auto worldState = engine::world::createInitialSimulationWorld(fixtureSeed);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Water;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = fixture.exchangeLongwave;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    auto& astronomy = configuration.astronomyConfiguration;
    astronomy.enableSolarInsolation = true;
    astronomy.enableTidalSpinEvolution = false;
    astronomy.axialObliquityRadians = 0.0;
    astronomy.initialEpochAgeSeconds = astronomy.solarMainSequenceAgeSeconds;
    astronomy.presentSolarConstantWattsPerSquareMeter = fixture.solarConstantWattsPerSquareMeter;
    astronomy.presentSiderealAngularVelocityRadiansPerSecond = 1.0e-10;
    astronomy.orbitalPeriodSeconds = 1.0e12;

    const auto sunDirection = simulation::astronomy::evaluatePlanetaryAstronomy(astronomy, intervalSeconds / 2.0).sunDirectionUnit;
    const auto& grid = worldState.planetGrid;
    std::size_t cellIndex = 0U;
    double highestCosineZenith = 0.0;
    for (std::size_t index = 0; index < grid.cellDirections.size(); ++index) {
        const double cosineZenith = simulation::math::computeDotProduct(grid.cellDirections[index], sunDirection);
        if (cosineZenith > highestCosineZenith) {
            cellIndex = index;
            highestCosineZenith = cosineZenith;
        }
    }

    const auto water = getMaterialProperties(MaterialIdentifier::Water);
    const double volumetricHeatCapacity = water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin;
    const double initialSpecificEnthalpy = computeLockupSpecificEnthalpyEquivalentKelvin(MaterialIdentifier::Water) +
        fixture.initialEnergyAboveLockupJoulesPerSquareMeter / (volumetricHeatCapacity * columnDepthMeters);
    // The catalog's pure water transition is isothermal. Seed the mush by enthalpy so its optical material
    // can start on either side of lockup at the same physical temperature.
    const auto phase = equilibratePhaseFromEnthalpy(initialSpecificEnthalpy, MaterialIdentifier::Water);
    if (phase.effectiveMaterialIdentifier != fixture.startingMaterial) {
        return false;
    }
    auto& planet = worldState.initialPlanetState;
    planet = simulation::planet::initializePlanetState(grid, configuration);
    std::ranges::fill(planet.fluidDepthMeters, columnDepthMeters);
    std::ranges::fill(planet.depthTemperatureProduct, columnDepthMeters * initialSpecificEnthalpy);
    std::ranges::fill(planet.temperatureKelvin, phase.temperatureKelvin);
    std::ranges::fill(planet.solidFraction, phase.solidFraction);
    std::ranges::fill(planet.cellMaterialIdentifiers, phase.effectiveMaterialIdentifier);
    planet.initialTotalFluidMassKilograms = columnDepthMeters * grid.totalSurfaceAreaSquareMeters *
        water.referenceDensityKilogramsPerCubicMeter;
    planet.initialTotalThermalEnergyJoules = columnDepthMeters * grid.totalSurfaceAreaSquareMeters *
        initialSpecificEnthalpy * volumetricHeatCapacity;

    const auto startingOptics = getMaterialProperties(fixture.startingMaterial);
    const auto endingOptics = getMaterialProperties(fixture.endingMaterial);
    const double incidentFlux = highestCosineZenith * fixture.solarConstantWattsPerSquareMeter;
    const double startingShortwave = incidentFlux * (1.0 - computeSurfaceSolarAlbedo(startingOptics));
    const double endingShortwave = incidentFlux * (1.0 - computeSurfaceSolarAlbedo(endingOptics));
    const auto outgoingLongwave = [&](const MaterialProperties& optics) {
        return fixture.exchangeLongwave
            ? computeRadiativeHeatFluxWattsPerSquareMeter(
                  optics.thermalEmissivity, water.solidusTemperatureKelvin, configuration.spaceBackgroundTemperatureKelvin
              )
            : 0.0;
    };
    const double startingLongwave = outgoingLongwave(startingOptics);
    const double endingLongwave = outgoingLongwave(endingOptics);
    // While latent heat holds temperature constant, Stefan-Boltzmann exchange and insolation are constant
    // within each optical phase. Time on each side follows directly from the initial energy offset.
    const double secondsInStartingOptics = fixture.startingMaterial == fixture.endingMaterial
        ? intervalSeconds
        : -fixture.initialEnergyAboveLockupJoulesPerSquareMeter / (startingShortwave - startingLongwave);
    if (secondsInStartingOptics <= 0.0 || secondsInStartingOptics > intervalSeconds) {
        return false;
    }
    const double secondsInEndingOptics = intervalSeconds - secondsInStartingOptics;
    const double expectedAbsorption = startingShortwave * secondsInStartingOptics + endingShortwave * secondsInEndingOptics;
    const double expectedRadiation = startingLongwave * secondsInStartingOptics + endingLongwave * secondsInEndingOptics;

    constexpr std::array<std::size_t, 3> liveStepCounts{1U, 2U, 0U};
    std::array<ColumnRadiation, liveStepCounts.size()> samples{};
    bool allPassed = true;
    for (std::size_t index = 0; index < samples.size(); ++index) {
        const std::size_t liveStepCount = liveStepCounts[index];
        auto& sample = samples[index];
        const bool ran = runPlanetaryRadiation(graphicsDevice, worldState, cellIndex, liveStepCount, volumetricHeatCapacity, sample);
        // The small column starts within FP32 rounding distance of the lockup threshold. Allow two
        // enthalpy ulps in its split time, mapped to the optical contrast rather than full incident flux.
        const float roundedEnthalpy = static_cast<float>(initialSpecificEnthalpy);
        const double enthalpyUncertainty = 2.0 *
            (std::nextafter(roundedEnthalpy, std::numeric_limits<float>::infinity()) - roundedEnthalpy) *
            volumetricHeatCapacity * columnDepthMeters;
        const double timeUncertainty = enthalpyUncertainty / std::abs(startingShortwave - startingLongwave);
        const double solarTolerance = 1.0e-3 + timeUncertainty * std::abs(endingShortwave - startingShortwave);
        const double longwaveTolerance = 1.0e-3 + timeUncertainty * std::abs(endingLongwave - startingLongwave);
        const bool passed = ran && sample.endingMaterial == fixture.endingMaterial &&
            std::abs(sample.absorbedJoulesPerSquareMeter - expectedAbsorption) < solarTolerance &&
            std::abs(sample.radiatedJoulesPerSquareMeter - expectedRadiation) < longwaveTolerance &&
            std::abs(sample.finalOutgoingWattsPerSquareMeter - endingLongwave) < 0.05 &&
            (liveStepCount == 2U || std::abs(sample.meanAbsorbedWattsPerSquareMeter * intervalSeconds -
                                           sample.absorbedJoulesPerSquareMeter) < 1.0e-3) &&
            std::abs(sample.heatChangeJoulesPerSquareMeter + sample.radiatedJoulesPerSquareMeter -
                     sample.absorbedJoulesPerSquareMeter) < 1.0e-3;
        std::printf(
            "[test-gpu] #208 %s %zu live steps (0=jump): %s | solar %.5f vs %.5f | longwave %.5f vs %.5f J/m²"
            " | outgoing %.3f vs %.3f W/m² | material %u | residual %.3g\n",
            fixture.name, liveStepCount, passed ? "PASS" : "FAIL",
            sample.absorbedJoulesPerSquareMeter, expectedAbsorption, sample.radiatedJoulesPerSquareMeter, expectedRadiation,
            sample.finalOutgoingWattsPerSquareMeter, endingLongwave, static_cast<unsigned>(sample.endingMaterial),
            sample.heatChangeJoulesPerSquareMeter + sample.radiatedJoulesPerSquareMeter - sample.absorbedJoulesPerSquareMeter
        );
        allPassed = allPassed && passed;
    }
    // Both crossing fixtures switch in the first half step. With constant illumination,
    // subdivision leaves the same first segment and divides the second segment's constant flux.
    const auto agreesWithSingleStep = [&](const ColumnRadiation& sample) {
        return std::abs(sample.absorbedJoulesPerSquareMeter - samples.front().absorbedJoulesPerSquareMeter) < 1.0e-3 &&
            std::abs(sample.radiatedJoulesPerSquareMeter - samples.front().radiatedJoulesPerSquareMeter) < 1.0e-3;
    };
    const bool pathsAgree = agreesWithSingleStep(samples[1]) && agreesWithSingleStep(samples[2]);
    if (!pathsAgree) {
        std::fprintf(stderr, "[test-gpu] #208 %s live, subdivided and jump ledgers differ by more than 0.001 J/m²\n",
            fixture.name);
    }
    return allPassed && pathsAgree;
}

} // namespace

bool verifyLivePhaseOptics(const render::device::GraphicsDevice& graphicsDevice) {
    bool allPassed = true;
    for (const auto& fixture : std::array{
             OpticalTransitionFixture{"melting", 7000.0, -6.0, MaterialIdentifier::Ice, MaterialIdentifier::Water},
             OpticalTransitionFixture{"freezing", 160.0, 0.9, MaterialIdentifier::Water, MaterialIdentifier::Ice},
             OpticalTransitionFixture{"stays locked", 7000.0, -30.0, MaterialIdentifier::Ice, MaterialIdentifier::Ice},
             OpticalTransitionFixture{"solar-only melting", 7000.0, -6.0, MaterialIdentifier::Ice, MaterialIdentifier::Water, false},
         }) {
        allPassed = verifyOpticalTransition(graphicsDevice, fixture) && allPassed;
    }
    return allPassed;
}

} // namespace derivean::application::test
