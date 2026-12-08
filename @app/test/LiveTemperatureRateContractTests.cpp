// Cohesive live planet telemetry contract with production-GPU fixtures for cooling, phase change, and transport (265 lines).
#include "GpuContractTests.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double liveStepSeconds = 1.0 / 60.0;
using simulation::material::MaterialIdentifier;

engine::world::SimulationWorldState makeCoolingWorld(
    MaterialIdentifier material, double temperatureKelvin, double depthMeters
) {
    auto world = engine::world::createInitialSimulationWorld(158ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    world.isSimulationPaused = false;
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material;
    configuration.initialMeanTemperatureKelvin = temperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.referenceFluidDepthMeters = depthMeters;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    configuration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    auto& initialState = world.initialPlanetState;
    const double initializedDepthMeters = initialState.fluidDepthMeters.front();
    if (initializedDepthMeters != depthMeters) {
        // The procedural seeder imposes a 1 m minimum. This controlled column retains its
        // specific enthalpy while setting the depth independently of that terrain policy.
        const double depthScale = depthMeters / initializedDepthMeters;
        std::fill(initialState.fluidDepthMeters.begin(), initialState.fluidDepthMeters.end(), depthMeters);
        for (double& columnEnthalpy : initialState.depthTemperatureProduct) {
            columnEnthalpy *= depthScale;
        }
        initialState.initialTotalThermalEnergyJoules *= depthScale;
    }
    world.currentPlanetState = initialState;
    return world;
}

bool advanceLiveTicks(
    SDL_GPUDevice* device,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world,
    unsigned int tickCount
) {
    SDL_GPUCommandBuffer* buffer = SDL_AcquireGPUCommandBuffer(device);
    if (buffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(buffer, world);
    for (unsigned int tickIndex = 0U; tickIndex < tickCount; ++tickIndex) {
        const double seconds = engine::world::consumeFrameSimulationDeltaSeconds(world, liveStepSeconds);
        simulationEngine.dispatchFrameSimulation(
            buffer, world, seconds, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(buffer);
    const bool completed = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    return completed;
}

bool downloadFirstPlanetCell(
    const render::simulation::GpuSimulationEngine& simulationEngine, engine::gpu::GpuPlanetCellState& cell
) {
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleLayers;
    if (!simulationEngine.downloadActivePlanetAndMantleStates(cells, mantleLayers) || cells.empty()) {
        return false;
    }
    cell = cells.front();
    return true;
}

double readColumnEnthalpy(const engine::gpu::GpuPlanetCellState& cell) {
    return static_cast<double>(cell.depthTemperatureProduct) + cell.depthTemperatureProductLow;
}

double readRadiatedColumnEnthalpy(const engine::gpu::GpuPlanetCellState& cell) {
    return static_cast<double>(cell.cumulativeRadiatedDepthTemperature) + cell.cumulativeRadiatedDepthTemperatureLow;
}

bool verifySmallMoltenCoolingRate(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double temperatureKelvin = 2250.0;
    constexpr double depthMeters = 2000.0;
    const auto material = simulation::material::makeMoltenMaterial(MaterialIdentifier::Peridotite);
    auto world = makeCoolingWorld(material, temperatureKelvin, depthMeters);
    const auto properties = simulation::material::getMaterialProperties(material);
    const double heatCapacity = properties.referenceDensityKilogramsPerCubicMeter *
        properties.specificHeatCapacityJoulesPerKilogramKelvin * depthMeters;
    const double backgroundTemperature = world.planetConfiguration.spaceBackgroundTemperatureKelvin;
    const double expectedCoolingRate = -properties.thermalEmissivity *
        simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        (std::pow(temperatureKelvin, 4) - std::pow(backgroundTemperature, 4)) / heatCapacity;

    // Place the first tick across a binary32 column-enthalpy carry to exercise the split subtraction.
    auto& initialState = world.initialPlanetState;
    const double initialColumnEnthalpy = initialState.depthTemperatureProduct.front();
    const float highWord = static_cast<float>(initialColumnEnthalpy);
    const double highWordSpacing = highWord - std::nextafter(highWord, 0.0f);
    const double seededColumnEnthalpy = highWord - 0.5 * highWordSpacing -
        0.5 * expectedCoolingRate * liveStepSeconds * depthMeters;
    const double seededTemperature = simulation::material::equilibratePhaseFromEnthalpy(
        seededColumnEnthalpy / depthMeters, material
    ).temperatureKelvin;
    std::fill(initialState.depthTemperatureProduct.begin(), initialState.depthTemperatureProduct.end(), seededColumnEnthalpy);
    std::fill(initialState.temperatureKelvin.begin(), initialState.temperatureKelvin.end(), seededTemperature);
    initialState.initialTotalThermalEnergyJoules +=
        (seededColumnEnthalpy - initialColumnEnthalpy) * heatCapacity / depthMeters * world.planetGrid.totalSurfaceAreaSquareMeters;
    world.currentPlanetState = initialState;

    render::simulation::GpuSimulationEngine simulationEngine;
    engine::gpu::GpuPlanetCellState initialCell;
    if (!simulationEngine.initialize(graphicsDevice, world) || !downloadFirstPlanetCell(simulationEngine, initialCell)) {
        return false;
    }
    const auto device = graphicsDevice.deviceHandle();
    for (const unsigned int tickCount : {1U, 39U, 40U, 60U}) {
        engine::gpu::GpuPlanetCellState cooledCell;
        if (!advanceLiveTicks(device, simulationEngine, world, tickCount) ||
            !downloadFirstPlanetCell(simulationEngine, cooledCell) ||
            !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
            return false;
        }
        const double measuredCoolingRate = cooledCell.temperatureRateKelvinPerSecond;
        const double inspectedRate = world.currentPlanetState.temperatureRateKelvinPerSecond.front();
        // Over 140 ticks the analytic instantaneous flux drifts by less than 10^-6 relative.
        // Leave 0.2% for material and solver arithmetic while resolving the roughly 3 microkelvin per tick.
        if (!(std::abs(measuredCoolingRate - expectedCoolingRate) <= std::abs(expectedCoolingRate) * 0.002) ||
            inspectedRate != measuredCoolingRate || cooledCell.solidFraction != 0.0f ||
            cooledCell.fluidDepthMeters != initialCell.fluidDepthMeters ||
            (tickCount == 1U && cooledCell.depthTemperatureProduct == initialCell.depthTemperatureProduct)) {
            std::fprintf(stderr, "[test-gpu] #158 molten tick %llu: rate %.9g K/s, readback %.9g, expected %.9g\n",
                static_cast<unsigned long long>(world.completedSimulationSteps),
                measuredCoolingRate, inspectedRate, expectedCoolingRate);
            return false;
        }
    }

    engine::gpu::GpuPlanetCellState finalCell;
    if (!downloadFirstPlanetCell(simulationEngine, finalCell)) {
        return false;
    }
    const double lostEnthalpy = readColumnEnthalpy(initialCell) - readColumnEnthalpy(finalCell);
    const double radiatedEnthalpy = readRadiatedColumnEnthalpy(finalCell) - readRadiatedColumnEnthalpy(initialCell);
    std::printf("[test-gpu] #158 molten 140 ticks: %.9g K/s, heat %.9g K m, radiated %.9g K m\n",
        finalCell.temperatureRateKelvinPerSecond, lostEnthalpy, radiatedEnthalpy);
    return radiatedEnthalpy > 0.0 && std::abs(lostEnthalpy - radiatedEnthalpy) < radiatedEnthalpy * 1.0e-6;
}

bool verifyAdvectedTemperatureRate(const render::device::GraphicsDevice& graphicsDevice) {
    const auto material = simulation::material::makeMoltenMaterial(MaterialIdentifier::Peridotite);
    auto world = makeCoolingWorld(material, 2250.0, 2000.0);
    world.planetConfiguration.surfaceGravityMetersPerSecondSquared = 9.80665;
    world.planetConfiguration.enableRadiativeCoolingToSpace = false;
    auto& initialState = world.initialPlanetState;
    // Alternate columns so a single fixed tick changes representable depths on the planetary grid.
    for (std::size_t cellIndex = 0U; cellIndex < initialState.fluidDepthMeters.size(); ++cellIndex) {
        const bool deeperColumn = (cellIndex % 2U) == 0U;
        const double depth = deeperColumn ? 2250.0 : 1750.0;
        const double temperature = deeperColumn ? 2300.0 : 2250.0;
        initialState.fluidDepthMeters[cellIndex] = depth;
        initialState.temperatureKelvin[cellIndex] = temperature;
        initialState.depthTemperatureProduct[cellIndex] =
            depth * simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperature, material);
    }
    world.currentPlanetState = initialState;

    render::simulation::GpuSimulationEngine simulationEngine;
    std::vector<engine::gpu::GpuPlanetCellState> before;
    std::vector<engine::gpu::GpuPlanetCellState> after;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleLayers;
    if (!simulationEngine.initialize(graphicsDevice, world) ||
        !simulationEngine.downloadActivePlanetAndMantleStates(before, mantleLayers) ||
        !advanceLiveTicks(graphicsDevice.deviceHandle(), simulationEngine, world, 1U) ||
        !simulationEngine.downloadActivePlanetAndMantleStates(after, mantleLayers) || before.size() != after.size()) {
        return false;
    }

    std::size_t changedDepthCells = 0U;
    double maximumRateError = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < before.size(); ++cellIndex) {
        const auto& initial = before[cellIndex];
        const auto& evolved = after[cellIndex];
        if (initial.fluidDepthMeters == evolved.fluidDepthMeters ||
            initial.solidFraction != 0.0f || evolved.solidFraction != 0.0f) {
            continue;
        }
        ++changedDepthCells;
        const double expectedRate = (readColumnEnthalpy(evolved) / evolved.fluidDepthMeters -
            readColumnEnthalpy(initial) / initial.fluidDepthMeters) / liveStepSeconds;
        const double rateError = std::abs(evolved.temperatureRateKelvinPerSecond - expectedRate);
        if (!std::isfinite(rateError)) {
            return false;
        }
        maximumRateError = std::max(maximumRateError, rateError);
    }
    std::printf("[test-gpu] #158 transport: %zu molten cells changed depth, max rate error %.9g K/s\n",
        changedDepthCells, maximumRateError);
    return changedDepthCells > 0U && maximumRateError < 1.0e-6;
}

bool verifyCoolingIntoIsothermalPhase(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double liquidusTemperatureKelvin = 273.15;
    constexpr double temperatureAboveLiquidusKelvin = 0.00025;
    constexpr double depthMeters = 0.0012;
    auto world = makeCoolingWorld(MaterialIdentifier::Water, liquidusTemperatureKelvin + temperatureAboveLiquidusKelvin,
        depthMeters);
    render::simulation::GpuSimulationEngine simulationEngine;
    engine::gpu::GpuPlanetCellState liquidCell;
    engine::gpu::GpuPlanetCellState beginningToFreeze;
    engine::gpu::GpuPlanetCellState continuingToFreeze;
    const auto device = graphicsDevice.deviceHandle();
    if (!simulationEngine.initialize(graphicsDevice, world) || !downloadFirstPlanetCell(simulationEngine, liquidCell) ||
        !advanceLiveTicks(device, simulationEngine, world, 1U) || !downloadFirstPlanetCell(simulationEngine, beginningToFreeze) ||
        !advanceLiveTicks(device, simulationEngine, world, 1U) || !downloadFirstPlanetCell(simulationEngine, continuingToFreeze)) {
        return false;
    }

    const double expectedSensibleCoolingRate = -temperatureAboveLiquidusKelvin / liveStepSeconds;
    // Allow one rounded binary32 Kelvin ulp at the represented water phase boundary.
    const double crossingTolerance = 0x1p-15 / liveStepSeconds;
    const double firstRate = beginningToFreeze.temperatureRateKelvinPerSecond;
    const double ongoingRate = continuingToFreeze.temperatureRateKelvinPerSecond;
    const double lostEnthalpy = readColumnEnthalpy(liquidCell) - readColumnEnthalpy(continuingToFreeze);
    const double radiatedEnthalpy = readRadiatedColumnEnthalpy(continuingToFreeze) - readRadiatedColumnEnthalpy(liquidCell);
    std::printf("[test-gpu] #158 water: crossing %.9g K/s, plateau %.9g K/s, frozen %.8g -> %.8g -> %.8g, "
        "heat %.9g K m, radiated %.9g K m\n",
        firstRate, ongoingRate, liquidCell.solidFraction, beginningToFreeze.solidFraction,
        continuingToFreeze.solidFraction, lostEnthalpy, radiatedEnthalpy);
    return liquidCell.solidFraction == 0.0f && beginningToFreeze.solidFraction > 0.0f &&
        continuingToFreeze.solidFraction > beginningToFreeze.solidFraction &&
        std::abs(firstRate - expectedSensibleCoolingRate) < crossingTolerance && ongoingRate == 0.0 &&
        radiatedEnthalpy > 0.0 && std::abs(lostEnthalpy - radiatedEnthalpy) < radiatedEnthalpy * 1.0e-6;
}

} // namespace

bool verifyLiveTemperatureRate(const render::device::GraphicsDevice& graphicsDevice) {
    const bool moltenCoolingVerified = verifySmallMoltenCoolingRate(graphicsDevice);
    const bool isothermalCoolingVerified = verifyCoolingIntoIsothermalPhase(graphicsDevice);
    const bool advectedTemperatureVerified = verifyAdvectedTemperatureRate(graphicsDevice);
    return moltenCoolingVerified && isothermalCoolingVerified && advectedTemperatureVerified;
}

} // namespace derivean::application::test
