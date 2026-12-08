#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

bool verifyAirlessMixedHemisphereOutgassing(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3843ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 500.0;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = false;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const double specificHeat = options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    constexpr double injectedMassPerSquareMeter = 2500.0;
    const double injectedEnthalpyPerSquareMeter = injectedMassPerSquareMeter * specificHeat * 600.0;
    double expectedOutgassedMassKilograms = 0.0;
    double expectedOutgassedEnergyJoules = 0.0;
    std::uint32_t outgassedSampleCell = 0U;
    std::uint32_t vacuumSampleCell = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        const double cellArea = worldState.planetGrid.cellAreasSquareMeters[cellIndex];
        if (worldState.planetGrid.cellDirections[cellIndex].coordinateY >= 0.0) {
            worldState.initialPlanetState.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex] =
                injectedMassPerSquareMeter;
            worldState.initialPlanetState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] =
                injectedEnthalpyPerSquareMeter;
            expectedOutgassedMassKilograms += cellArea * injectedMassPerSquareMeter;
            expectedOutgassedEnergyJoules += cellArea * injectedEnthalpyPerSquareMeter;
            outgassedSampleCell = cellIndex;
        } else {
            // Spurious enthalpy with zero mass must clear without booking unbacked outgassed energy.
            worldState.initialPlanetState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] = 1.0e6;
            vacuumSampleCell = cellIndex;
        }
    }
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved =
        advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 5, 1.0 / 60.0) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, simulationEngine, worldState, 1, julianYearSeconds);
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphereStates;
    const bool downloaded = evolved && simulationEngine.downloadActivePlanetAtmosphereStates(atmosphereStates);
    simulationEngine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double massInjectionRelativeError =
        std::abs(diagnostics.totalOutgassedAtmosphereMassKilograms - expectedOutgassedMassKilograms) /
        expectedOutgassedMassKilograms;
    const double energyInjectionRelativeError =
        std::abs(diagnostics.totalOutgassedAtmosphereEnergyJoules - expectedOutgassedEnergyJoules) /
        expectedOutgassedEnergyJoules;
    const double pendingRemaining =
        std::abs(static_cast<double>(atmosphereStates[outgassedSampleCell].pendingOutgassingMassKilogramsPerSquareMeter)) +
        std::abs(static_cast<double>(atmosphereStates[outgassedSampleCell].pendingOutgassingEnthalpyJoulesPerSquareMeter)) +
        std::abs(static_cast<double>(atmosphereStates[vacuumSampleCell].pendingOutgassingEnthalpyJoulesPerSquareMeter));
    const double vacuumCellMass =
        static_cast<double>(atmosphereStates[vacuumSampleCell].lowerLayerMassKilogramsPerSquareMeterHigh);
    const double vacuumCellOutgassedEnergy =
        static_cast<double>(atmosphereStates[vacuumSampleCell].cumulativeOutgassedEnthalpyJoulesPerSquareMeterHigh);
    const double outgassedCellTemperature =
        static_cast<double>(atmosphereStates[outgassedSampleCell].lowerLayerTemperatureKelvin);

    if (massInjectionRelativeError > 1.0e-6 ||
        energyInjectionRelativeError > 1.0e-6 ||
        std::abs(diagnostics.relativeAtmosphereMassDrift) > 1.0e-10 ||
        std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-9 ||
        pendingRemaining > 0.0 ||
        vacuumCellMass != 0.0 ||
        vacuumCellOutgassedEnergy != 0.0 ||
        !std::isfinite(outgassedCellTemperature) ||
        outgassedCellTemperature <= 1.0) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (airless mixed outgassing): massError=%.3e energyError=%.3e "
            "massDrift=%.3e energyDrift=%.3e pending=%.3e vacuumMass=%.3e vacuumEnergy=%.3e temperature=%.2f\n",
            massInjectionRelativeError,
            energyInjectionRelativeError,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            pendingRemaining,
            vacuumCellMass,
            vacuumCellOutgassedEnergy,
            outgassedCellTemperature
        );
        return false;
    }
    return true;
}

bool verifyIncrementalOutgassingOnActiveAtmosphere(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3844ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.enableInteriorGeothermalHeat = true;
    options.enableRadiogenicDecay = true;
    options.initialMeanTemperatureKelvin = 1600.0;
    options.referenceFluidDepthMeters = 200.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const double specificHeat = options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    constexpr double injectedMassPerSquareMeter = 1000.0;
    const double injectedEnthalpyPerSquareMeter = injectedMassPerSquareMeter * specificHeat * 800.0;
    const double expectedOutgassedMassKilograms =
        worldState.planetGrid.totalSurfaceAreaSquareMeters * injectedMassPerSquareMeter;
    const double expectedOutgassedEnergyJoules =
        worldState.planetGrid.totalSurfaceAreaSquareMeters * injectedEnthalpyPerSquareMeter;

    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        worldState.initialPlanetState.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex] =
            injectedMassPerSquareMeter;
        worldState.initialPlanetState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] =
            injectedEnthalpyPerSquareMeter;
    }
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceRadiativeTimeJumpsAndSync(
        graphicsDevice, simulationEngine, worldState, 1, 10.0 * julianYearSeconds
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double massInjectionRelativeError =
        std::abs(diagnostics.totalOutgassedAtmosphereMassKilograms - expectedOutgassedMassKilograms) /
        expectedOutgassedMassKilograms;
    const double energyInjectionRelativeError =
        std::abs(diagnostics.totalOutgassedAtmosphereEnergyJoules - expectedOutgassedEnergyJoules) /
        expectedOutgassedEnergyJoules;
    const double normalizedResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));

    if (massInjectionRelativeError > 1.0e-6 ||
        energyInjectionRelativeError > 1.0e-6 ||
        std::abs(diagnostics.relativeAtmosphereMassDrift) > 1.0e-10 ||
        std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-9 ||
        normalizedResidual > 1.0e-7) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (incremental outgassing): massError=%.3e energyError=%.3e "
            "massDrift=%.3e energyDrift=%.3e residual=%.3e\n",
            massInjectionRelativeError,
            energyInjectionRelativeError,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            normalizedResidual
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] outgassing channel (airless + incremental +10y): massDrift=%+.2e energyDrift=%+.2e\n",
        diagnostics.relativeAtmosphereMassDrift,
        diagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace

bool verifyAtmosphereOutgassingChannel(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyAirlessMixedHemisphereOutgassing(graphicsDevice) &&
           verifyIncrementalOutgassingOnActiveAtmosphere(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
