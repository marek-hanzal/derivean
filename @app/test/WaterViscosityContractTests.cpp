#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

namespace {

constexpr double waterDepthMeters = 0.01;
constexpr double initialSpeedMetersPerSecond = 0.1;
// One surface substep, so the drag response uses a single timestep at both scales.
constexpr double stepDurationSeconds = 0.004;

bool measureDampedWaterSpeeds(
    const render::device::GraphicsDevice& graphicsDevice,
    double temperatureKelvin,
    double& planetSpeedMetersPerSecond,
    double& surfaceSpeedMetersPerSecond
) {
    using namespace simulation;
    constexpr auto water = material::MaterialIdentifier::Water;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = water;
    configuration.referenceFluidDepthMeters = waterDepthMeters;
    configuration.initialMeanTemperatureKelvin = temperatureKelvin;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.turbulentBasalDragCoefficient = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.astronomyConfiguration.enableCoriolisForce = false;
    planet::applyPlanetPhysicsToggles(configuration, {false, false, false, false});
    configuration.interiorConfiguration.enableRadiogenicDecay = false;

    world.initialPlanetState = planet::initializePlanetState(world.planetGrid, configuration);
    auto& state = world.initialPlanetState;
    const double columnEnthalpy = waterDepthMeters *
        material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, water);
    const double columnMomentum = waterDepthMeters * initialSpeedMetersPerSecond;
    for (std::uint32_t cellIndex = 0; cellIndex < world.planetGrid.totalCellCount; ++cellIndex) {
        state.fluidDepthMeters[cellIndex] = waterDepthMeters;
        state.depthTemperatureProduct[cellIndex] = columnEnthalpy;
        const auto& direction = world.planetGrid.cellDirections[cellIndex];
        // Smooth eastward zonal flow, with the maximum speed on the equator.
        state.momentumComponentX[cellIndex] = columnMomentum * direction.coordinateZ;
        state.momentumComponentY[cellIndex] = 0.0;
        state.momentumComponentZ[cellIndex] = -columnMomentum * direction.coordinateX;
    }
    world.latestPlanetDiagnostics = planet::computePlanetDiagnostics(world.planetGrid, configuration, state);
    state.initialTotalFluidMassKilograms = world.latestPlanetDiagnostics.totalFluidMassKilograms;
    world.currentPlanetState = state;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    engine::gpu::GpuSurfaceCellState surfaceCell{};
    surfaceCell.fluidDepthMeters = static_cast<float>(waterDepthMeters);
    surfaceCell.momentumEastMetersSquaredPerSecond = static_cast<float>(columnMomentum);
    surfaceCell.temperatureKelvin = static_cast<float>(temperatureKelvin);
    surfaceCell.depthTemperatureProduct = static_cast<float>(columnEnthalpy);
    surfaceCell.gpuMaterialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(water));
    surfaceCell.thermodynamicMaterialIndex = surfaceCell.gpuMaterialIndex;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates(engine::gpu::gpuSurfaceTotalCellCount, surfaceCell);
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    stepEngineDesktopOrder(graphicsDevice, simulationEngine, world, stepDurationSeconds);
    if (!simulationEngine.syncCurrentPlanetStateBlocking(world) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceStates)) {
        return false;
    }

    const auto& centerCell = surfaceStates[flatSurfaceIndex(
        0U, engine::gpu::gpuSurfaceDomainDimension / 2U, engine::gpu::gpuSurfaceDomainDimension / 2U
    )];
    const auto& planetState = world.currentPlanetState;
    for (std::uint32_t cellIndex = 0; cellIndex < world.planetGrid.totalCellCount; ++cellIndex) {
        const double cellSpeed = std::hypot(
            planetState.momentumComponentX[cellIndex],
            planetState.momentumComponentY[cellIndex],
            planetState.momentumComponentZ[cellIndex]
        ) / planetState.fluidDepthMeters[cellIndex];
        planetSpeedMetersPerSecond = std::max(planetSpeedMetersPerSecond, cellSpeed);
    }
    surfaceSpeedMetersPerSecond = centerCell.momentumEastMetersSquaredPerSecond / centerCell.fluidDepthMeters;
    const double massDrift = world.latestPlanetDiagnostics.relativeMassDrift;
    const bool stateIsValid =
        std::abs(centerCell.fluidDepthMeters - waterDepthMeters) < 1.0e-8 &&
        std::abs(centerCell.temperatureKelvin - temperatureKelvin) < 1.0e-3 &&
        std::abs(massDrift) < 1.0e-6;
    if (!stateIsValid) {
        std::fprintf(stderr, "[test-gpu] #146 fixture: depth=%.9g m, temperature=%.9g K, mass drift=%+.3e\n",
                     centerCell.fluidDepthMeters, centerCell.temperatureKelvin, massDrift);
    }
    return stateIsValid;
}

} // namespace

bool verifyWaterViscosity146(const render::device::GraphicsDevice& graphicsDevice) {
    double coldPlanetSpeed = 0.0;
    double warmPlanetSpeed = 0.0;
    double coldSurfaceSpeed = 0.0;
    double warmSurfaceSpeed = 0.0;
    if (!measureDampedWaterSpeeds(graphicsDevice, 278.15, coldPlanetSpeed, coldSurfaceSpeed) ||
        !measureDampedWaterSpeeds(graphicsDevice, 368.15, warmPlanetSpeed, warmSurfaceSpeed)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#146 water viscosity fixture setup or conservation)\n");
        return false;
    }

    // Kestin et al. (1978), Table 7, measured-data correlation at 5 and 95 °C.
    constexpr double coldViscosityPascalSeconds = 1519.3e-6;
    constexpr double warmViscosityPascalSeconds = 297.8e-6;
    const auto waterProperties = simulation::material::getMaterialProperties(simulation::material::MaterialIdentifier::Water);
    const auto analyticSurfaceSpeed = [&](double viscosityPascalSeconds) {
        const double molecularDragPerSecond = 3.0 * viscosityPascalSeconds /
            (waterProperties.referenceDensityKilogramsPerCubicMeter * waterDepthMeters * waterDepthMeters);
        const double turbulentDragPerSecond =
            waterProperties.basalDragCoefficient * initialSpeedMetersPerSecond / waterDepthMeters;
        return initialSpeedMetersPerSecond /
            (1.0 + stepDurationSeconds * (molecularDragPerSecond + turbulentDragPerSecond));
    };
    const double expectedSpeedDifference =
        analyticSurfaceSpeed(warmViscosityPascalSeconds) - analyticSurfaceSpeed(coldViscosityPascalSeconds);
    // Compare the planetary temperature effect at identical geometry and flux, allowing FP32 readback rounding.
    constexpr double speedToleranceMetersPerSecond = 4.0e-7;
    const bool passed =
        std::abs(warmPlanetSpeed - coldPlanetSpeed - expectedSpeedDifference) < speedToleranceMetersPerSecond &&
        std::abs(coldSurfaceSpeed - analyticSurfaceSpeed(coldViscosityPascalSeconds)) < speedToleranceMetersPerSecond &&
        std::abs(warmSurfaceSpeed - analyticSurfaceSpeed(warmViscosityPascalSeconds)) < speedToleranceMetersPerSecond;
    std::printf(
        "[test-gpu] #146 water viscosity %s: planet 5/95 C %.9f/%.9f, surface %.9f/%.9f, expected speed gap %.9f m/s\n",
        passed ? "PASS" : "FAIL",
        coldPlanetSpeed, warmPlanetSpeed, coldSurfaceSpeed, warmSurfaceSpeed, expectedSpeedDifference
    );
    return passed;
}

} // namespace derivean::application::test
