#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

bool verifyZeroAerosolBitExactParity(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions disabledOptions{};
    disabledOptions.randomSeed = 3856ULL;
    disabledOptions.enablePlanetaryAtmosphere = true;
    disabledOptions.enableRadiativeCoolingToSpace = true;
    disabledOptions.enableSolarInsolation = true;
    disabledOptions.initialMeanTemperatureKelvin = 320.0;
    disabledOptions.referenceFluidDepthMeters = 25.0;
    disabledOptions.atmosphereConfiguration.enableAtmosphericDynamics = true;
    disabledOptions.atmosphereConfiguration.enableAtmosphericTracerTransport = false;

    AtmosphereWorldOptions enabledZeroOptions = disabledOptions;
    enabledZeroOptions.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState disabledWorld = createAtmosphereContractWorld(disabledOptions);
    engine::world::SimulationWorldState enabledZeroWorld = createAtmosphereContractWorld(enabledZeroOptions);

    render::simulation::GpuSimulationEngine disabledEngine;
    render::simulation::GpuSimulationEngine enabledZeroEngine;
    if (!disabledEngine.initialize(graphicsDevice, disabledWorld) ||
        !enabledZeroEngine.initialize(graphicsDevice, enabledZeroWorld)) {
        disabledEngine.shutdown();
        enabledZeroEngine.shutdown();
        return false;
    }

    const bool evolved =
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, disabledEngine, disabledWorld, 2, 3600.0) &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, enabledZeroEngine, enabledZeroWorld, 2, 3600.0) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, disabledEngine, disabledWorld, 1, julianYearSeconds) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, enabledZeroEngine, enabledZeroWorld, 1, julianYearSeconds);

    std::vector<engine::gpu::GpuPlanetCellState> disabledCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> disabledMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> disabledAtmosphere;
    std::vector<engine::gpu::GpuPlanetCellState> zeroCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> zeroMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> zeroAtmosphere;
    const bool downloaded =
        evolved &&
        disabledEngine.downloadActivePlanetAndMantleStates(disabledCells, disabledMantle) &&
        disabledEngine.downloadActivePlanetAtmosphereStates(disabledAtmosphere) &&
        enabledZeroEngine.downloadActivePlanetAndMantleStates(zeroCells, zeroMantle) &&
        enabledZeroEngine.downloadActivePlanetAtmosphereStates(zeroAtmosphere);
    disabledEngine.shutdown();
    enabledZeroEngine.shutdown();

    const bool bitExact =
        downloaded &&
        buffersBitIdentical(disabledCells, zeroCells) &&
        buffersBitIdentical(disabledMantle, zeroMantle) &&
        buffersBitIdentical(disabledAtmosphere, zeroAtmosphere);
    if (!bitExact) {
        std::fprintf(stderr, "[test-atmosphere-tracer] FAILED (zero-aerosol bit-exact parity)\n");
        return false;
    }
    return true;
}

bool verifyLivePendingSourceBeerLambertAndSteadyEquilibrium(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3857ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.longwaveOpticalDepth = 1.8;
    options.atmosphereConfiguration.shortwaveOpticalDepth = 0.0;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.enableAtmosphericDynamics = false;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 260.0;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 220.0;

    const double extinctionCrossSection =
        options.atmosphereConfiguration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram;
    const double targetOpticalDepth = std::log(2.0);
    const double expectedTransmittance = 0.5;
    const double upperAerosolMass = targetOpticalDepth / extinctionCrossSection;

    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState aerosolWorld = createAtmosphereContractWorld(options);
    for (std::uint32_t cellIndex = 0U; cellIndex < aerosolWorld.planetGrid.totalCellCount; ++cellIndex) {
        aerosolWorld.initialPlanetState
            .atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter[cellIndex] = upperAerosolMass;
        aerosolWorld.initialPlanetState
            .atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter[cellIndex] = upperAerosolMass * 5.0e5;
    }
    aerosolWorld.currentPlanetState = aerosolWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine controlEngine;
    render::simulation::GpuSimulationEngine aerosolEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !aerosolEngine.initialize(graphicsDevice, aerosolWorld)) {
        controlEngine.shutdown();
        aerosolEngine.shutdown();
        return false;
    }

    const bool liveEvolved =
        advanceLiveGpuStepsAndSync(graphicsDevice, controlEngine, controlWorld, 1, 60.0) &&
        advanceLiveGpuStepsAndSync(graphicsDevice, aerosolEngine, aerosolWorld, 1, 60.0);
    controlEngine.shutdown();
    const double liveSolarRatio =
        aerosolWorld.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules /
        std::max(controlWorld.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules, 1.0);
    const double liveRatioError = std::abs(liveSolarRatio - expectedTransmittance);
    const double liveEnergyDrift = std::abs(aerosolWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift);

    const bool equilibriumEvolved =
        liveEvolved &&
        advanceOrbitalWarpYearsAndSync(graphicsDevice, aerosolEngine, aerosolWorld, 25.0, 512U);
    aerosolEngine.shutdown();
    if (!equilibriumEvolved) {
        return false;
    }

    const auto peridotiteProperties =
        simulation::material::getMaterialProperties(simulation::material::MaterialIdentifier::Peridotite);
    const double surfaceEmissivity = peridotiteProperties.thermalEmissivity;
    const double surfaceAlbedo = simulation::material::computeSurfaceSolarAlbedo(peridotiteProperties);
    const double solarConstant = aerosolWorld.latestPlanetDiagnostics.solarConstantWattsPerSquareMeter;
    const auto& state = aerosolWorld.currentPlanetState;
    const auto& grid = aerosolWorld.planetGrid;
    double maximumTemperatureErrorKelvin = 0.0;
    double meanEquatorialSurfaceTemperature = 0.0;
    double unattenuatedEquatorialSurfaceTemperature = 0.0;
    std::uint32_t equatorialCount = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double sineLatitude = std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0);
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
        if (cosineLatitude < 0.98) {
            continue;
        }
        const double dailyMeanSolar = (solarConstant / std::numbers::pi) * cosineLatitude;
        const auto opticalProperties = simulation::planet::evaluateTwoLayerOpticalProperties(
            options.atmosphereConfiguration,
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex],
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex],
            aerosolWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared
        );
        const auto attenuatedEquilibrium = simulation::planet::computeAnalyticTwoLayerRadiativeEquilibrium(
            opticalProperties, surfaceEmissivity, surfaceAlbedo,
            dailyMeanSolar * expectedTransmittance, options.spaceBackgroundTemperatureKelvin
        );
        const auto unattenuatedEquilibrium = simulation::planet::computeAnalyticTwoLayerRadiativeEquilibrium(
            opticalProperties, surfaceEmissivity, surfaceAlbedo,
            dailyMeanSolar, options.spaceBackgroundTemperatureKelvin
        );
        maximumTemperatureErrorKelvin = std::max({
            maximumTemperatureErrorKelvin,
            std::abs(state.temperatureKelvin[cellIndex] - attenuatedEquilibrium.surfaceTemperatureKelvin),
            std::abs(state.atmosphereLowerLayerTemperatureKelvin[cellIndex] - attenuatedEquilibrium.lowerLayerTemperatureKelvin),
            std::abs(state.atmosphereUpperLayerTemperatureKelvin[cellIndex] - attenuatedEquilibrium.upperLayerTemperatureKelvin),
        });
        meanEquatorialSurfaceTemperature += state.temperatureKelvin[cellIndex];
        unattenuatedEquatorialSurfaceTemperature += unattenuatedEquilibrium.surfaceTemperatureKelvin;
        ++equatorialCount;
    }

    const double meanCoolingKelvin =
        (unattenuatedEquatorialSurfaceTemperature - meanEquatorialSurfaceTemperature) /
        std::max<double>(1.0, static_cast<double>(equatorialCount));
    const auto& equilibriumDiagnostics = aerosolWorld.latestPlanetDiagnostics;
    const bool passed =
        equatorialCount > 0U &&
        liveRatioError < 1.0e-5 &&
        liveEnergyDrift < 1.0e-9 &&
        maximumTemperatureErrorKelvin < 0.25 &&
        meanCoolingKelvin > 40.0 &&
        std::abs(equilibriumDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        std::abs(equilibriumDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-12;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (Beer-Lambert live/steady): liveRatio=%.6f (error=%.2e) "
            "liveDrift=%.2e maxTempError=%.3f K cooling=%.2f K eqDrift=%.2e tracerDrift=%.2e\n",
            liveSolarRatio, liveRatioError, liveEnergyDrift, maximumTemperatureErrorKelvin, meanCoolingKelvin,
            equilibriumDiagnostics.relativeEnergyBudgetDrift, equilibriumDiagnostics.relativeAtmosphereTracerMassDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] Beer-Lambert (tau=ln2): liveRatio=%.6f eqMaxError=%.3f K cooling=-%.1f K "
        "energyDrift=%+.2e\n",
        liveSolarRatio, maximumTemperatureErrorKelvin, meanCoolingKelvin,
        equilibriumDiagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace

bool verifyAtmosphereTracerBeerLambertAttenuation(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyZeroAerosolBitExactParity(graphicsDevice) &&
           verifyLivePendingSourceBeerLambertAndSteadyEquilibrium(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
