#include "atmosphere/AtmosphereDynamicsContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereEdgeFlux.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

bool verifyDynamicAirlessOutgassingExpansion(const render::device::GraphicsDevice& graphicsDevice) {
    atmosphere::AtmosphereWorldOptions options{};
    options.randomSeed = 3846ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 500.0;
    options.referenceFluidDepthMeters = 20.0;
    options.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;

    engine::world::SimulationWorldState worldState = atmosphere::createAtmosphereContractWorld(options);
    const double specificHeat = options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    constexpr double injectedMassPerSquareMeter = 2500.0;
    const double injectedEnthalpyPerSquareMeter = injectedMassPerSquareMeter * specificHeat * 600.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        if (worldState.planetGrid.cellDirections[cellIndex].coordinateY >= 0.0) {
            worldState.initialPlanetState.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex] =
                injectedMassPerSquareMeter;
            worldState.initialPlanetState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] =
                injectedEnthalpyPerSquareMeter;
        }
    }
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = atmosphere::advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 4, 1800.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& state = worldState.currentPlanetState;
    const auto& grid = worldState.planetGrid;
    double upperLayerMassKilograms = 0.0;
    double southernExpansionMassKilograms = 0.0;
    bool allFiniteAndValid = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerTemperature = state.atmosphereLowerLayerTemperatureKelvin[cellIndex];
        const double upperTemperature = state.atmosphereUpperLayerTemperatureKelvin[cellIndex];
        if (!std::isfinite(lowerMass) || !std::isfinite(upperMass) ||
            lowerMass < 0.0 || upperMass < 0.0 ||
            !std::isfinite(lowerTemperature) || !std::isfinite(upperTemperature) ||
            lowerTemperature < 0.0 || upperTemperature < 0.0) {
            allFiniteAndValid = false;
            break;
        }
        upperLayerMassKilograms += cellArea * upperMass;
        if (grid.cellDirections[cellIndex].coordinateY < 0.0) {
            southernExpansionMassKilograms += cellArea * (lowerMass + upperMass);
        }
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double normalizedResidual =
        std::abs(atmosphere::computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const bool passed =
        allFiniteAndValid &&
        upperLayerMassKilograms > 1.0e15 &&
        diagnostics.totalUpperAtmosphereThermalEnergyJoules > 1.0e20 &&
        diagnostics.meanUpperAtmosphereTemperatureKelvin > 100.0 &&
        southernExpansionMassKilograms > 1.0e14 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        normalizedResidual < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (airless dynamic outgassing): finite=%d upperMass=%.3e "
            "upperTemperature=%.2f southMass=%.3e massDrift=%.3e energyDrift=%.3e residual=%.3e\n",
            allFiniteAndValid ? 1 : 0,
            upperLayerMassKilograms,
            diagnostics.meanUpperAtmosphereTemperatureKelvin,
            southernExpansionMassKilograms,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            normalizedResidual
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] airless dynamic outgassing (+2h): upperMass=%.3e kg upperTemperature=%.1f K "
        "southMass=%.3e kg massDrift=%+.2e energyDrift=%+.2e\n",
        upperLayerMassKilograms,
        diagnostics.meanUpperAtmosphereTemperatureKelvin,
        southernExpansionMassKilograms,
        diagnostics.relativeAtmosphereMassDrift,
        diagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace

bool verifyPlanetaryAtmosphereDynamics384(const render::device::GraphicsDevice& graphicsDevice) {
    const auto suiteStartTime = std::chrono::steady_clock::now();

    if (!atmosphere::verifyAtmosphereWellBalancedMountain(graphicsDevice) ||
        !atmosphere::verifyAtmosphereDynamicConservation(graphicsDevice) ||
        !atmosphere::verifyAtmosphereGlobalCirculationAndRotation(graphicsDevice) ||
        !atmosphere::verifyAtmosphereDynamicsNullFenceRollback(graphicsDevice) ||
        !verifyDynamicAirlessOutgassingExpansion(graphicsDevice)) {
        return false;
    }

    constexpr std::size_t defaultCellCount = 40962U;
    constexpr std::size_t defaultEdgeCount = 122880U;
    constexpr std::size_t atmosphereStateBytes =
        defaultCellCount *
        sizeof(engine::gpu::GpuPlanetAtmosphereCellState) *
        render::simulation::GpuSimulationResources::kPlanetBufferSlotCount;
    constexpr std::size_t atmosphereEdgeFluxBytes =
        defaultEdgeCount * sizeof(engine::gpu::GpuPlanetAtmosphereEdgeFlux);
    const double stateMebibytes = static_cast<double>(atmosphereStateBytes) / (1024.0 * 1024.0);
    const double edgeFluxMebibytes = static_cast<double>(atmosphereEdgeFluxBytes) / (1024.0 * 1024.0);
    const double elapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStartTime).count();

    std::printf(
        "[test-atmosphere-dynamics] PASS (#384 2-layer SCVT wind dynamics in %.2f s, "
        "VRAM=%.2f MiB state + %.2f MiB edgeFlux)\n",
        elapsedSeconds,
        stateMebibytes,
        edgeFluxMebibytes
    );
    return true;
}

bool verifyFastPlanetaryAtmosphereDynamics384(const render::device::GraphicsDevice& graphicsDevice) {
    atmosphere::AtmosphereWorldOptions options{};
    options.randomSeed = 3840ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 288.0;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 288.0;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 288.0;

    engine::world::SimulationWorldState worldState = atmosphere::createAtmosphereContractWorld(options);
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        const auto& direction = worldState.planetGrid.cellDirections[cellIndex];
        const double distanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] =
            8000.0 * std::exp(-distanceSquared / 0.06);
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        worldState.planetGrid, worldState.planetConfiguration, 288.0, worldState.initialPlanetState
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = atmosphere::advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 1, 1800.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-12 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-12;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-fast] FAILED (#384 mountain rest): wind(lower/upper)=%.2e/%.2e m/s mass=%.2e energy=%.2e\n",
            diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
            diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test
