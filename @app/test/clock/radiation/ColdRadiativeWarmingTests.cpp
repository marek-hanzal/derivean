#include "clock/radiation/RadiationClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test::clock::radiation {

bool verifyColdRadiativeWarmingSemigroup(const render::device::GraphicsDevice& graphicsDevice) {
    using simulation::material::MaterialIdentifier;
    namespace material = simulation::material;
    constexpr double initialTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    constexpr double backgroundTemperatureKelvin = 300.0;
    constexpr double layerDepthMeters = 1.0;
    // The normalized deficit is in [0.5, 1). Allow eight float spacings across two steps and readback.
    constexpr double temperatureToleranceKelvin = 4.0 * std::numeric_limits<float>::epsilon() *
        backgroundTemperatureKelvin;
    const auto water = material::getMaterialProperties(MaterialIdentifier::Water);
    const auto ice = material::getMaterialProperties(MaterialIdentifier::Ice);
    const double arealHeatCapacity = layerDepthMeters * water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin *
        material::computeSolidSpecificHeatCapacityRatio(MaterialIdentifier::Water);
    const auto warmingRateKelvinPerSecond = [&](double temperatureKelvin) {
        return -material::computeRadiativeHeatFluxWattsPerSquareMeter(
            ice.thermalEmissivity, temperatureKelvin, backgroundTemperatureKelvin
        ) / arealHeatCapacity;
    };

    const auto runJumps = [&](double durationSeconds, int jumpCount, double& warmingKelvin) {
        auto world = engine::world::createInitialSimulationWorld(42ULL);
        auto& configuration = world.planetConfiguration;
        configuration.primaryFluidMaterial = MaterialIdentifier::Water;
        configuration.referenceFluidDepthMeters = layerDepthMeters;
        configuration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
        configuration.initialTemperatureAnomalyKelvin = 0.0;
        configuration.initialWaveAmplitudeMeters = 0.0;
        configuration.spaceBackgroundTemperatureKelvin = backgroundTemperatureKelvin;
        configuration.astronomyConfiguration.enableSolarInsolation = false;
        configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        configuration.interiorConfiguration.enableRadiogenicDecay = false;
        world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
        world.currentPlanetState = world.initialPlanetState;
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, world)) {
            return false;
        }
        for (int jumpIndex = 0; jumpIndex < jumpCount; ++jumpIndex) {
            auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            if (!simulationEngine.beginFrameSubmission(commandBuffer, world)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, world, durationSeconds / jumpCount);
            auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &world);
            if (fence == nullptr || world.pendingRadiativeTimeJumpSeconds != 0.0) {
                return false;
            }
        }
        if (!simulationEngine.syncCurrentPlanetStateBlocking(world)) {
            return false;
        }
        const auto& initial = world.initialPlanetState;
        const auto& final = world.currentPlanetState;
        warmingKelvin = final.temperatureKelvin.front() - initial.temperatureKelvin.front();
        const double enthalpyGain = final.depthTemperatureProduct.front() - initial.depthTemperatureProduct.front();
        const double radiated = final.cumulativeRadiatedDepthTemperature.front();
        return final.elapsedTimeSeconds == durationSeconds &&
            final.fluidDepthMeters.front() == layerDepthMeters &&
            final.cellMaterialIdentifiers.front() == MaterialIdentifier::Ice &&
            final.solidFraction.front() == 1.0 &&
            radiated < 0.0 && std::abs(enthalpyGain + radiated) < 1.0e-6;
    };

    bool passed = true;
    // These durations straddle the observed FP32 stall near dimensionless time 0.00105.
    for (double durationSeconds : {1471.0, 1480.0, 1489.0}) {
        double singleWarmingKelvin = 0.0;
        double splitWarmingKelvin = 0.0;
        const bool singleValid = runJumps(durationSeconds, 1, singleWarmingKelvin);
        const bool splitValid = runJumps(durationSeconds, 2, splitWarmingKelvin);
        // The warming rate decreases with temperature, so endpoint fluxes bound the integrated gain.
        const double upperWarmingKelvin = durationSeconds * warmingRateKelvinPerSecond(initialTemperatureKelvin);
        const double lowerWarmingKelvin = durationSeconds *
            warmingRateKelvinPerSecond(initialTemperatureKelvin + upperWarmingKelvin);
        const bool casePassed = singleValid && splitValid &&
            singleWarmingKelvin >= lowerWarmingKelvin - temperatureToleranceKelvin &&
            singleWarmingKelvin <= upperWarmingKelvin + temperatureToleranceKelvin &&
            std::abs(singleWarmingKelvin - splitWarmingKelvin) <= temperatureToleranceKelvin;
        std::printf(
            "[test-gpu] #353 cold warming %.0f s: single=%.7f K split=%.7f K bounds=%.7f..%.7f K "
            "valid=%d/%d (%s)\n",
            durationSeconds, singleWarmingKelvin, splitWarmingKelvin, lowerWarmingKelvin, upperWarmingKelvin,
            singleValid, splitValid, casePassed ? "PASS" : "FAIL"
        );
        passed = casePassed && passed;
    }
    return passed;
}

} // namespace derivean::application::test::clock::radiation
