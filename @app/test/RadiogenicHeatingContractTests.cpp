#include "GpuContractTests.hpp"
#include "RadiogenicExchangeTests.hpp"

#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

bool verifyRadiogenicHeatingCase(
    const render::device::GraphicsDevice& graphicsDevice,
    bool enableGeothermalExchange,
    bool enableRadiogenicDecay,
    bool enableRadiativeCooling
) {
    constexpr double monthSeconds = 365.25 * 86400.0 / 12.0;
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(93ULL);
    auto& configuration = world.planetConfiguration;
    configuration.targetCellSpacingKilometers = 1500.0;
    configuration.enableRadiativeCoolingToSpace = enableRadiativeCooling;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    auto& interior = configuration.interiorConfiguration;
    interior.enableInteriorGeothermalHeat = enableGeothermalExchange;
    interior.enableRadiogenicDecay = enableRadiogenicDecay;
    // Isolate the source even with the active two-layer mantle. Remove surface heat exchange and
    // use a uniform isothermal mantle to eliminate lateral and vertical temperature contrasts.
    interior.crustThermalConductivityWattsPerMeterKelvin = 0.0;
    interior.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
    interior.upperMantleInitialTemperatureOffsetKelvin = 0.0;
    interior.initialMantlePerturbationRmsKelvin = 0.0;
    world.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    world.currentPlanetState = world.initialPlanetState;
    const auto initialDiagnostics = simulation::planet::computePlanetDiagnostics(
        world.planetGrid, configuration, world.initialPlanetState
    );
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    const bool isInsulated = !enableRadiativeCooling && !enableGeothermalExchange;
    std::vector<engine::gpu::GpuPlanetCellState> initialCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> initialMantleLayers;
    if (isInsulated && !engine.downloadActivePlanetAndMantleStates(initialCells, initialMantleLayers)) {
        return false;
    }

    engine::world::queueOrbitalTimeWarpDuration(world, monthSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    const std::uint32_t steps = engine.dispatchOrbitalTimeWarpBudget(commandBuffer, world, 0.0, 1U);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer) || steps != 1U || !engine.syncCurrentPlanetStateBlocking(world)) {
        return false;
    }

    if (isInsulated) {
        std::vector<engine::gpu::GpuPlanetCellState> finalCells;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> finalMantleLayers;
        if (!engine.downloadActivePlanetAndMantleStates(finalCells, finalMantleLayers) ||
            finalCells.size() != initialCells.size() || finalMantleLayers.size() != initialMantleLayers.size()) {
            return false;
        }
        for (std::size_t cellIndex = 0; cellIndex < finalCells.size(); ++cellIndex) {
            auto finalCell = finalCells[cellIndex];
            const auto& initialCell = initialCells[cellIndex];
            finalCell.mantleTemperatureDeltaHigh = initialCell.mantleTemperatureDeltaHigh;
            finalCell.mantleTemperatureDeltaLow = initialCell.mantleTemperatureDeltaLow;
            finalCell.cumulativeRadiogenicMantleDeltaHigh = initialCell.cumulativeRadiogenicMantleDeltaHigh;
            finalCell.cumulativeRadiogenicMantleDeltaLow = initialCell.cumulativeRadiogenicMantleDeltaLow;
            if (std::memcmp(&finalCell, &initialCell, sizeof(finalCell)) != 0) {
                std::fprintf(stderr, "[test-166] Insulated radiogenic step changed unrelated planet state at cell %zu.\n", cellIndex);
                return false;
            }
        }
        if (std::memcmp(
                finalMantleLayers.data(),
                initialMantleLayers.data(),
                finalMantleLayers.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
            ) != 0) {
            std::fprintf(stderr, "[test-166] Insulated radiogenic step changed inactive lower mantle state.\n");
            return false;
        }
    }

    const double mantleMassKilograms = world.planetGrid.totalSurfaceAreaSquareMeters *
        interior.mantleReferenceDensityKilogramsPerCubicMeter * interior.mantleEffectiveThermalThicknessMeters;
    const double expectedRadiogenicJoules = mantleMassKilograms *
        simulation::interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            interior, configuration.astronomyConfiguration.initialEpochAgeSeconds, monthSeconds
        );
    const auto& diagnostics = world.latestPlanetDiagnostics;
    // Allow FP32 rounding when the analytic interval source is packed into a GPU uniform.
    const double energyToleranceJoules = expectedRadiogenicJoules * 1.0e-5;
    const double mantleEnergyErrorJoules = std::abs(diagnostics.totalMantleEnergyDeltaJoules - expectedRadiogenicJoules);
    const double radiogenicLedgerErrorJoules = std::abs(diagnostics.totalRadiogenicEnergyJoules - expectedRadiogenicJoules);
    const double initialSurfaceEnergyJoules = world.initialPlanetState.initialTotalThermalEnergyJoules;
    const double energyResidualJoules = diagnostics.totalThermalEnergyJoules - initialSurfaceEnergyJoules +
        diagnostics.totalRadiatedEnergyJoules + diagnostics.totalMantleEnergyDeltaJoules -
        diagnostics.totalRadiogenicEnergyJoules;
    const double energyBudgetScaleJoules = initialSurfaceEnergyJoules + (enableGeothermalExchange || enableRadiogenicDecay
        ? world.initialPlanetState.initialTotalMantleEnergyJoules
        : 0.0);
    const double budgetTolerance = 1.0e-10 * initialSurfaceEnergyJoules;
    const bool passed =
        diagnostics.elapsedTimeSeconds == monthSeconds &&
        (world.initialPlanetState.lastInstantaneousRadiogenicPowerWatts > 0.0) == enableRadiogenicDecay &&
        (initialDiagnostics.instantaneousRadiogenicPowerWatts > 0.0) == enableRadiogenicDecay &&
        (diagnostics.instantaneousRadiogenicPowerWatts > 0.0) == enableRadiogenicDecay &&
        (diagnostics.totalRadiatedEnergyJoules > 0.0) == enableRadiativeCooling &&
        diagnostics.instantaneousGeothermalPowerWatts == 0.0 &&
        mantleEnergyErrorJoules <= energyToleranceJoules &&
        radiogenicLedgerErrorJoules <= energyToleranceJoules &&
        std::abs(energyResidualJoules) <= budgetTolerance &&
        std::abs(diagnostics.relativeEnergyBudgetDrift * energyBudgetScaleJoules - energyResidualJoules) <=
            1.0e-12 * initialSurfaceEnergyJoules;
    std::printf(
        "[test-166] geothermal=%d decay=%d radiation=%d expected=%.6e J source=%.6e J mantle=%.6e J "
        "geothermal power=%.6e W residual=%+.3e J %s\n",
        enableGeothermalExchange, enableRadiogenicDecay, enableRadiativeCooling, expectedRadiogenicJoules,
        diagnostics.totalRadiogenicEnergyJoules, diagnostics.totalMantleEnergyDeltaJoules,
        diagnostics.instantaneousGeothermalPowerWatts, energyResidualJoules, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifyIndependentRadiogenicHeating(const render::device::GraphicsDevice& graphicsDevice) {
    bool passed = true;
    for (const bool enableRadiogenicDecay : {false, true}) {
        for (const bool enableGeothermalExchange : {false, true}) {
            passed = verifyRadiogenicHeatingCase(graphicsDevice, enableGeothermalExchange, enableRadiogenicDecay, true)
                && passed;
        }
        passed = verifyRadiogenicHeatingCase(graphicsDevice, false, enableRadiogenicDecay, false) && passed;
    }
    return verifyRadiogenicExchange(graphicsDevice) && passed;
}

} // namespace derivean::application::test
