#include "RadiogenicExchangeTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

constexpr double monthSeconds = 365.25 * 86400.0 / 12.0;
constexpr double conductanceWattsPerSquareMeterKelvin = 3.0;
constexpr double columnDepthMeters = 1.0;
enum class ExchangeCondition { Liquid, CoolingReversal, Melting, BelowFloor, AtFloor };

// Closed-form convolution of a constant source with the two-reservoir relaxation kernel.
double expectedExchangeJoulesPerSquareMeter(
    double capacityJoulesPerSquareMeterKelvin, double contrastKelvin,
    double heatingRateKelvinPerSecond, double durationSeconds
) {
    const double relaxationSeconds = capacityJoulesPerSquareMeterKelvin / conductanceWattsPerSquareMeterKelvin;
    const double relaxedFraction = -std::expm1(-durationSeconds / relaxationSeconds);
    return capacityJoulesPerSquareMeterKelvin * (
        contrastKelvin * relaxedFraction + heatingRateKelvinPerSecond *
            (durationSeconds - relaxationSeconds * relaxedFraction)
    );
}

bool verifyRadiogenicExchangeCase(
    const render::device::GraphicsDevice& graphicsDevice, ExchangeCondition condition, std::uint32_t jumpRequestCount
) {
    using namespace simulation;
    const bool startsOnMeltingPlateau = condition == ExchangeCondition::Melting;
    const bool startsBelowFloor = condition == ExchangeCondition::BelowFloor;
    const bool startsAtFloor = condition == ExchangeCondition::AtFloor;
    const double sourceTemperatureRiseKelvin = startsAtFloor ? 10.0 : 30.0;
    auto worldState = engine::world::createInitialSimulationWorld(190ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.targetCellSpacingKilometers = 1500.0;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = columnDepthMeters;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.minimumTemperatureKelvin = 100.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;

    const auto water = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double volumetricHeatCapacity = water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin;
    const double liquidCapacity = columnDepthMeters * volumetricHeatCapacity;
    const double surfaceTemperatureKelvin = startsOnMeltingPlateau ? water.solidusTemperatureKelvin :
        (startsAtFloor ? 275.0 : 290.0);
    double initialContrastKelvin = 0.0;
    switch (condition) {
        case ExchangeCondition::CoolingReversal: initialContrastKelvin = -4.0; break;
        case ExchangeCondition::BelowFloor: initialContrastKelvin = -15.0; break;
        case ExchangeCondition::AtFloor: initialContrastKelvin = 15.0; break;
        case ExchangeCondition::Liquid:
        case ExchangeCondition::Melting: break;
    }
    auto& interiorConfiguration = configuration.interiorConfiguration;
    interiorConfiguration.enableCrustalGrowth = false;
    interiorConfiguration.enableMantleConvectionAndPlumes = false;
    interiorConfiguration.enableDifferentiationAndIsostasy = false;
    interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = conductanceWattsPerSquareMeterKelvin;
    interiorConfiguration.convectiveBoundaryLayerMinimumThicknessMeters = 1.0;
    interiorConfiguration.initialCrustThicknessMeters = 0.0;
    interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
    interiorConfiguration.initialMantlePotentialTemperatureKelvin = surfaceTemperatureKelvin + initialContrastKelvin;
    if (startsBelowFloor || startsAtFloor) {
        interiorConfiguration.minimumMantleTemperatureKelvin = 290.0;
    }
    interiorConfiguration.mantleEffectiveThermalThicknessMeters = 1.0;
    interiorConfiguration.enableRadiogenicDecay = true;
    interiorConfiguration.radiogenicReferenceAgeSeconds = configuration.astronomyConfiguration.initialEpochAgeSeconds;
    interiorConfiguration.uranium238HalfLifeSeconds = 1.0e18 * monthSeconds;
    interiorConfiguration.uranium238PresentPowerWattsPerKilogram = sourceTemperatureRiseKelvin *
        interiorConfiguration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin / monthSeconds;
    interiorConfiguration.uranium235PresentPowerWattsPerKilogram = 0.0;
    interiorConfiguration.thorium232PresentPowerWattsPerKilogram = 0.0;
    interiorConfiguration.potassium40PresentPowerWattsPerKilogram = 0.0;

    const double mantleCapacity = interiorConfiguration.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfiguration.mantleEffectiveThermalThicknessMeters *
        interiorConfiguration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double reducedLiquidCapacity = 1.0 / (1.0 / liquidCapacity + 1.0 / mantleCapacity);
    const double heatingRate = sourceTemperatureRiseKelvin / monthSeconds;
    const double phaseChangeTimeSeconds = startsOnMeltingPlateau ? monthSeconds / 3.0 : 0.0;
    // Choose the initial latent headroom so the analytic phase boundary occurs exactly at one third of the interval.
    const double latentExchange = expectedExchangeJoulesPerSquareMeter(
        mantleCapacity, initialContrastKelvin, heatingRate, phaseChangeTimeSeconds
    );
    const double contrastAtLiquidStart = initialContrastKelvin + heatingRate * phaseChangeTimeSeconds -
        latentExchange / mantleCapacity;
    double expectedSurfaceGain = latentExchange + expectedExchangeJoulesPerSquareMeter(
        reducedLiquidCapacity, contrastAtLiquidStart, heatingRate, monthSeconds - phaseChangeTimeSeconds
    );
    if (startsBelowFloor) {
        const double timeUntilFloorSeconds = -initialContrastKelvin / heatingRate;
        expectedSurfaceGain = expectedExchangeJoulesPerSquareMeter(
            reducedLiquidCapacity, 0.0, heatingRate, monthSeconds - timeUntilFloorSeconds
        );
    }
    if (startsAtFloor) {
        // While pinned, only the new source can leave the mantle. When the conductive
        // flux falls to that source rate, the mantle can rise freely above its floor.
        const double sourcePower = mantleCapacity * heatingRate;
        const double releaseContrastKelvin = sourcePower / conductanceWattsPerSquareMeterKelvin;
        const double energyWhilePinned = liquidCapacity * (initialContrastKelvin - releaseContrastKelvin);
        const double timeUntilReleaseSeconds = energyWhilePinned / sourcePower;
        expectedSurfaceGain = energyWhilePinned + expectedExchangeJoulesPerSquareMeter(
            reducedLiquidCapacity, releaseContrastKelvin, heatingRate, monthSeconds - timeUntilReleaseSeconds
        );
    }
    const double liquidusEnthalpy = material::computeLiquidusSpecificEnthalpyEquivalentKelvin(
        material::MaterialIdentifier::Water
    );
    const double initialEnthalpy = startsOnMeltingPlateau
        ? liquidusEnthalpy - latentExchange / liquidCapacity
        : material::computeSpecificEnthalpyEquivalentKelvin(surfaceTemperatureKelvin, material::MaterialIdentifier::Water);
    const auto equilibrium = material::equilibratePhaseFromEnthalpy(initialEnthalpy, material::MaterialIdentifier::Water);

    worldState.planetGrid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, configuration.lloydRelaxationIterations
    );
    worldState.initialPlanetState = planet::initializePlanetState(worldState.planetGrid, configuration);
    auto& initialState = worldState.initialPlanetState;
    for (std::size_t columnIndex = 0; columnIndex < initialState.fluidDepthMeters.size(); ++columnIndex) {
        initialState.fluidDepthMeters[columnIndex] = columnDepthMeters;
        initialState.depthTemperatureProduct[columnIndex] = columnDepthMeters * initialEnthalpy;
        initialState.temperatureKelvin[columnIndex] = equilibrium.temperatureKelvin;
        initialState.solidFraction[columnIndex] = equilibrium.solidFraction;
        initialState.cellMaterialIdentifiers[columnIndex] = equilibrium.effectiveMaterialIdentifier;
        initialState.mantleTemperatureDeltaKelvin[columnIndex] = 0.0;
        initialState.crustThicknessMeters[columnIndex] = 0.0;
    }
    worldState.currentPlanetState = initialState;
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    std::vector<engine::gpu::GpuPlanetCellState> startingColumns;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleLayers;
    if (!engine.initialize(graphicsDevice, worldState) || !engine.downloadActivePlanetAndMantleStates(startingColumns, mantleLayers)) {
        return false;
    }
    const std::uint64_t initialStepCount = worldState.completedSimulationSteps;
    for (std::uint32_t requestIndex = 0; requestIndex < jumpRequestCount; ++requestIndex) {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        engine.dispatchRadiativeTimeJump(commands, worldState, monthSeconds / jumpRequestCount);
        if (!SDL_SubmitGPUCommandBuffer(commands)) {
            return false;
        }
    }
    std::vector<engine::gpu::GpuPlanetCellState> finalColumns;
    if (!engine.downloadActivePlanetAndMantleStates(finalColumns, mantleLayers) || finalColumns.empty() || startingColumns.empty()) {
        return false;
    }

    const auto& startingColumn = startingColumns.front();
    const auto& finalColumn = finalColumns.front();
    const double surfaceGain = volumetricHeatCapacity *
        ((static_cast<double>(finalColumn.depthTemperatureProduct) - startingColumn.depthTemperatureProduct) +
            (static_cast<double>(finalColumn.depthTemperatureProductLow) - startingColumn.depthTemperatureProductLow));
    const double mantleGain = mantleCapacity *
        (static_cast<double>(finalColumn.mantleTemperatureDeltaHigh) + finalColumn.mantleTemperatureDeltaLow);
    const double sourceGain = mantleCapacity *
        (static_cast<double>(finalColumn.cumulativeRadiogenicMantleDeltaHigh) + finalColumn.cumulativeRadiogenicMantleDeltaLow);
    const double expectedSource = mantleCapacity * sourceTemperatureRiseKelvin;
    const double energyTolerance = expectedSource * 1.0e-5;
    // The test starts from CPU-to-GPU float initial conditions. Allow for their rounding near the phase boundary.
    const double analyticTolerance = expectedSource * 2.0e-4;
    const bool passed = std::abs(sourceGain - expectedSource) < energyTolerance &&
        std::abs(surfaceGain + mantleGain - sourceGain) < energyTolerance &&
        std::abs(surfaceGain - expectedSurfaceGain) < analyticTolerance &&
        std::abs(mantleGain - (expectedSource - expectedSurfaceGain)) < analyticTolerance &&
        finalColumn.solidFraction < 1.0e-4f;
    std::printf("[test-190] condition=%d contrast=%.1f K requests=%u gpuSteps=%llu surface=%.6f/%.6f MJ/m2 mantle=%.6f MJ/m2 budget=%+.3f J/m2 %s\n",
                static_cast<int>(condition), initialContrastKelvin, jumpRequestCount,
                static_cast<unsigned long long>(worldState.completedSimulationSteps - initialStepCount), surfaceGain * 1.0e-6,
                expectedSurfaceGain * 1.0e-6, mantleGain * 1.0e-6, surfaceGain + mantleGain - sourceGain,
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyRadiogenicExchange(const render::device::GraphicsDevice& graphicsDevice) {
    bool passed = true;
    for (const std::uint32_t jumpRequestCount : {1U, 32U}) {
        for (const auto condition : {ExchangeCondition::Liquid, ExchangeCondition::CoolingReversal, ExchangeCondition::Melting,
                                     ExchangeCondition::BelowFloor, ExchangeCondition::AtFloor}) {
            passed = verifyRadiogenicExchangeCase(graphicsDevice, condition, jumpRequestCount) && passed;
        }
    }
    return passed;
}

} // namespace derivean::application::test
