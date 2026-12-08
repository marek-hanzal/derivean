// Cohesive production GPU contracts for thin-film enthalpy, radiative and geothermal exchange, and drainage (313 lines).
#include "SurfaceFilmThermalContractTests.hpp"

#include "GpuContractTestHelpers.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

double readWaterEnthalpy(const engine::gpu::GpuSurfaceCellState& cell) {
    return static_cast<double>(cell.depthTemperatureProduct) + cell.depthTemperatureProductLow;
}

bool verifyThermalFilmPass(
    const render::device::GraphicsDevice& graphicsDevice,
    bool enableGeothermalExchange,
    double mantleTemperatureKelvin
) {
    namespace material = derivean::simulation::material;
    constexpr float initialTemperatureKelvin = 290.0f;
    constexpr float thermalColumnDepthMeters = 100.0f;
    const bool expectHeating = enableGeothermalExchange && mantleTemperatureKelvin > initialTemperatureKelvin;
    // Keep the weak negative exchange above the enthalpy residual's quantization at 0.1 mm.
    const double stepSeconds = enableGeothermalExchange && !expectHeating ? 1.0 : 1.0 / 60.0;
    auto world = engine::world::createInitialSimulationWorld(164ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = thermalColumnDepthMeters;
    configuration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.enableRadiativeCoolingToSpace = !enableGeothermalExchange;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = enableGeothermalExchange;
    configuration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTemperatureKelvin;
    configuration.interiorConfiguration.initialCrustThicknessMeters = 0.0;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    configuration.interiorConfiguration.enableCrustalGrowth = false;
    configuration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    world.initialPlanetState = derivean::simulation::planet::initializePlanetState(world.planetGrid, configuration);
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine simulationEngine;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells;
    if (!simulationEngine.initialize(graphicsDevice, world) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceCells)) {
        return false;
    }

    const float waterSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));
    const float graniteSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite));
    const double waterSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        initialTemperatureKelvin, material::MaterialIdentifier::Water
    );
    // Positive depths straddle the old 1 mm floor. The two dry columns model a drained film and solid substrate.
    constexpr std::array filmDepthsMeters{0.0001f, 0.001f, 0.002f, 0.0f, 0.0f};
    std::array<engine::gpu::GpuSurfaceCellState, filmDepthsMeters.size()> originalCells{};
    constexpr auto centerIndex = engine::gpu::gpuSurfaceDomainHalfDimension;
    for (std::size_t caseIndex = 0; caseIndex < filmDepthsMeters.size(); ++caseIndex) {
        const float depthMeters = filmDepthsMeters[caseIndex];
        auto& original = originalCells[caseIndex];
        original.fluidDepthMeters = depthMeters;
        original.momentumEastMetersSquaredPerSecond = depthMeters * 0.25f;
        original.momentumNorthMetersSquaredPerSecond = -depthMeters * 0.125f;
        original.temperatureKelvin = initialTemperatureKelvin;
        const double enthalpy = depthMeters * waterSpecificEnthalpy;
        original.depthTemperatureProduct = static_cast<float>(enthalpy);
        original.depthTemperatureProductLow = static_cast<float>(enthalpy - original.depthTemperatureProduct);
        original.thermalColumnDepthMeters = thermalColumnDepthMeters;
        original.bedrockElevationMeters = 1.25f;
        original.poreMoistureFraction = 0.10f;
        const bool solidSubstrate = caseIndex == filmDepthsMeters.size() - 1U;
        original.gpuMaterialIndex = solidSubstrate ? graniteSlot : waterSlot;
        original.thermodynamicMaterialIndex = original.gpuMaterialIndex;
        original.solidFraction = solidSubstrate ? 1.0f : 0.0f;
        surfaceCells[flatSurfaceIndex(0U, centerIndex + static_cast<std::uint32_t>(caseIndex), centerIndex)] = original;
    }

    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceCells)) {
        return false;
    }
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    // A short jump isolates the production thermal dispatch used by both live steps and jumps.
    simulationEngine.dispatchRadiativeTimeJump(commandBuffer, world, stepSeconds);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    if (fence == nullptr || !simulationEngine.downloadActiveSurfaceStates(surfaceCells)) {
        return false;
    }

    const auto water = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double volumetricHeatCapacity = water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin;
    const double radiativeFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        water.thermalEmissivity, initialTemperatureKelvin, configuration.spaceBackgroundTemperatureKelvin
    );
    // Over 1/60 s the temperature change of a 100 m column is under 0.000001 K. The initial flux
    // provides the independent radiative energy expectation to well within the FP32 test tolerance.
    const double radiativeChangePerMeter = -radiativeFlux * stepSeconds / (thermalColumnDepthMeters * volumetricHeatCapacity);
    constexpr std::size_t wetControlIndex = 2U;
    const auto& wetControl = surfaceCells[flatSurfaceIndex(0U, centerIndex + wetControlIndex, centerIndex)];
    const double referenceChangePerMeter = enableGeothermalExchange
        ? (readWaterEnthalpy(wetControl) - readWaterEnthalpy(originalCells[wetControlIndex])) / wetControl.fluidDepthMeters
        : radiativeChangePerMeter;

    bool passed = expectHeating ? referenceChangePerMeter > 0.0 : referenceChangePerMeter < 0.0;
    for (std::size_t caseIndex = 0; caseIndex < filmDepthsMeters.size(); ++caseIndex) {
        const auto& original = originalCells[caseIndex];
        const auto& updated = surfaceCells[flatSurfaceIndex(0U, centerIndex + static_cast<std::uint32_t>(caseIndex), centerIndex)];
        const double enthalpyChange = readWaterEnthalpy(updated) - readWaterEnthalpy(original);
        const double expectedChange = referenceChangePerMeter * original.fluidDepthMeters;
        const double radiated = static_cast<double>(updated.cumulativeRadiatedDepthTemperature) +
            updated.cumulativeRadiatedDepthTemperatureLow;
        const bool isDry = original.fluidDepthMeters == 0.0f;
        const double energyTolerance = std::abs(expectedChange) * 0.02;
        const double geothermal = readSurfaceGeothermalDepthEnthalpy(updated);
        const bool sourcesMatch = enableGeothermalExchange
            ? radiated == 0.0 && std::abs(geothermal - enthalpyChange) <= energyTolerance
            : geothermal == 0.0 && std::abs(radiated + enthalpyChange) <= energyTolerance;
        const bool energyMatches = sourcesMatch && (isDry
            ? updated.depthTemperatureProduct == 0.0f && updated.depthTemperatureProductLow == 0.0f
            : std::abs(enthalpyChange - expectedChange) <= energyTolerance);
        const bool columnPassed = energyMatches &&
            std::abs(updated.temperatureKelvin - original.temperatureKelvin) < 0.001f &&
            updated.fluidDepthMeters == original.fluidDepthMeters &&
            updated.momentumEastMetersSquaredPerSecond == original.momentumEastMetersSquaredPerSecond &&
            updated.momentumNorthMetersSquaredPerSecond == original.momentumNorthMetersSquaredPerSecond &&
            updated.gpuMaterialIndex == original.gpuMaterialIndex &&
            updated.thermodynamicMaterialIndex == original.thermodynamicMaterialIndex &&
            updated.solidFraction == original.solidFraction &&
            updated.bedrockElevationMeters == original.bedrockElevationMeters &&
            updated.poreMoistureFraction == original.poreMoistureFraction &&
            updated.thermalColumnDepthMeters == original.thermalColumnDepthMeters;
        std::printf(
            "[test-gpu] #164/#191 %s cell %zu: depth=%.4f mm T=%.6f K solid=%.3f momentum=(%g,%g) "
            "enthalpy delta=%+.9e / %+.9e K*m radiated=%+.9e K*m geothermal=%+.9e K*m (%s)\n",
            enableGeothermalExchange ? (expectHeating ? "geothermal heating" : "geothermal cooling") : "longwave", caseIndex,
            1000.0 * updated.fluidDepthMeters, updated.temperatureKelvin, updated.solidFraction,
            updated.momentumEastMetersSquaredPerSecond, updated.momentumNorthMetersSquaredPerSecond,
            enthalpyChange, expectedChange, radiated, geothermal, columnPassed ? "PASS" : "FAIL"
        );
        passed = passed && columnPassed;
    }
    return passed;
}

bool verifyThinFilmTransportAndGeothermal(const render::device::GraphicsDevice& graphicsDevice) {
    namespace gpu = render::simulation;
    namespace material = derivean::simulation::material;
    constexpr float initialTemperatureKelvin = 290.0f;
    constexpr float thermalColumnDepthMeters = 2000.0f;
    constexpr double stepSeconds = 1.0 / 60.0;
    constexpr auto centerIndex = engine::gpu::gpuSurfaceDomainHalfDimension;
    const auto filmIndex = flatSurfaceIndex(0U, centerIndex, centerIndex);
    const auto controlIndex = flatSurfaceIndex(0U, centerIndex + 1U, centerIndex);
    constexpr auto water = material::MaterialIdentifier::Water;
    const double initialSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(initialTemperatureKelvin, water);
    const auto makeWaterCell = [&](float depthMeters) {
        engine::gpu::GpuSurfaceCellState cell{};
        cell.fluidDepthMeters = depthMeters;
        cell.temperatureKelvin = initialTemperatureKelvin;
        const double enthalpy = depthMeters * initialSpecificEnthalpy;
        cell.depthTemperatureProduct = static_cast<float>(enthalpy);
        cell.depthTemperatureProductLow = static_cast<float>(enthalpy - cell.depthTemperatureProduct);
        cell.thermalColumnDepthMeters = thermalColumnDepthMeters;
        cell.gpuMaterialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(water));
        cell.thermodynamicMaterialIndex = cell.gpuMaterialIndex;
        return cell;
    };

    auto world = engine::world::createInitialSimulationWorld(281ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = water;
    configuration.referenceFluidDepthMeters = thermalColumnDepthMeters;
    configuration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.astronomyConfiguration.enableCoriolisForce = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    configuration.interiorConfiguration.enableCrustalGrowth = false;
    configuration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    world.initialPlanetState = derivean::simulation::planet::initializePlanetState(world.planetGrid, configuration);
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    struct ScopedSimulationResources {
        gpu::GpuSimulationResources resources{};
        ~ScopedSimulationResources() {
            gpu::releaseGpuSimulationResources(resources);
        }
    } scopedResources;
    auto& resources = scopedResources.resources;
    if (!gpu::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        return false;
    }

    auto basin = makeWaterCell(1.0f);
    // Flow past the shelf drives drainage through the reconstructed faces over a few live steps.
    constexpr float basinSpeedMetersPerSecond = 2.0f;
    basin.momentumEastMetersSquaredPerSecond = basin.fluidDepthMeters * basinSpeedMetersPerSecond;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells(engine::gpu::gpuSurfaceTotalCellCount, basin);
    constexpr float initialFilmDepthMeters = 2.0e-12f;
    surfaceCells[filmIndex] = makeWaterCell(initialFilmDepthMeters);
    surfaceCells[filmIndex].bedrockElevationMeters = 5.0f;
    if (!gpu::uploadActiveSurfaceStatesBlocking(resources, surfaceCells)) {
        return false;
    }
    float previousDepthMeters = initialFilmDepthMeters;
    float peakTemperatureKelvin = initialTemperatureKelvin;
    double peakSpecificEnthalpy = initialSpecificEnthalpy;
    bool drainingPassed = true;
    for (int step = 0; step < 15; ++step) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        gpu::dispatchSurfaceStep(commandBuffer, resources, world, world.surfaceAnchor,
            engine::world::readWorldSimulationClock(world), stepSeconds);
        if (!SDL_SubmitGPUCommandBuffer(commandBuffer) || !gpu::downloadActiveSurfaceStates(resources, surfaceCells)) {
            return false;
        }
        engine::world::advanceWorldSimulationClock(world, stepSeconds);
        const auto& film = surfaceCells[filmIndex];
        const double specificEnthalpy = readWaterEnthalpy(film) / film.fluidDepthMeters;
        drainingPassed = film.fluidDepthMeters > 0.0f && film.fluidDepthMeters < previousDepthMeters &&
            std::abs(film.temperatureKelvin - initialTemperatureKelvin) < 0.005f && film.solidFraction == 0.0f &&
            std::abs(specificEnthalpy - initialSpecificEnthalpy) < 0.005 && drainingPassed;
        previousDepthMeters = film.fluidDepthMeters;
        peakTemperatureKelvin = std::max(peakTemperatureKelvin, film.temperatureKelvin);
        peakSpecificEnthalpy = std::max(peakSpecificEnthalpy, specificEnthalpy);
    }
    drainingPassed = drainingPassed && previousDepthMeters < 1.0e-12f;
    std::printf(
        "[test-gpu] #281 draining film: depth %.6e -> %.6e m, peak T=%.6f K, peak excess enthalpy=%+.6f K (%s)\n",
        initialFilmDepthMeters, previousDepthMeters, peakTemperatureKelvin, peakSpecificEnthalpy - initialSpecificEnthalpy,
        drainingPassed ? "PASS" : "FAIL"
    );

    configuration.enableRadiativeCoolingToSpace = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = true;
    std::fill(surfaceCells.begin(), surfaceCells.end(), makeWaterCell(0.0f));
    constexpr float extremeFilmDepthMeters = 1.0e-37f;
    constexpr float controlDepthMeters = 0.001f;
    surfaceCells[filmIndex] = makeWaterCell(extremeFilmDepthMeters);
    surfaceCells[controlIndex] = makeWaterCell(controlDepthMeters);
    if (!gpu::uploadActiveSurfaceStatesBlocking(resources, surfaceCells)) {
        return false;
    }
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    // A long geothermal-only step makes the energy added to the film a normal float even at this depth.
    constexpr double geothermalSeconds = 10000.0 * 365.25 * 86400.0;
    if (gpu::dispatchSurfaceRadiativeCoolingPassWithClock(commandBuffer, resources, world, world.surfaceAnchor,
            engine::world::readWorldSimulationClock(world), geothermalSeconds) == 0U) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer) || !gpu::downloadActiveSurfaceStates(resources, surfaceCells)) {
        return false;
    }
    const auto& heatedFilm = surfaceCells[filmIndex];
    const auto& heatedControl = surfaceCells[controlIndex];
    const double filmSpecificEnthalpy = readWaterEnthalpy(heatedFilm) / extremeFilmDepthMeters;
    const double controlSpecificEnthalpy = readWaterEnthalpy(heatedControl) / controlDepthMeters;
    const bool geothermalPassed = heatedFilm.fluidDepthMeters == extremeFilmDepthMeters &&
        heatedFilm.thermalColumnDepthMeters == thermalColumnDepthMeters &&
        controlSpecificEnthalpy - initialSpecificEnthalpy > 0.25 &&
        std::abs(filmSpecificEnthalpy - controlSpecificEnthalpy) < 0.005 &&
        std::abs(heatedFilm.temperatureKelvin - heatedControl.temperatureKelvin) < 0.005f;
    std::printf(
        "[test-gpu] #281 geothermal %.3e m film: heat gain=%+.6f K, 1 mm control=%+.6f K, T=%.6f / %.6f K (%s)\n",
        extremeFilmDepthMeters, filmSpecificEnthalpy - initialSpecificEnthalpy,
        controlSpecificEnthalpy - initialSpecificEnthalpy, heatedFilm.temperatureKelvin, heatedControl.temperatureKelvin,
        geothermalPassed ? "PASS" : "FAIL"
    );
    return drainingPassed && geothermalPassed;
}

} // namespace

bool verifySurfaceFilmThermalDepth(const render::device::GraphicsDevice& graphicsDevice) {
    const bool longwavePassed = verifyThermalFilmPass(graphicsDevice, false, 500.0);
    const bool geothermalHeatingPassed = verifyThermalFilmPass(graphicsDevice, true, 500.0);
    const bool geothermalCoolingPassed = verifyThermalFilmPass(graphicsDevice, true, 280.0);
    const bool thinFilmPassed = verifyThinFilmTransportAndGeothermal(graphicsDevice);
    return longwavePassed && geothermalHeatingPassed && geothermalCoolingPassed && thinFilmPassed;
}

} // namespace derivean::application::test
