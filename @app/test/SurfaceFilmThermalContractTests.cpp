// Cohesive production GPU contracts for thin-film enthalpy, radiative and geothermal exchange, and drainage (395 lines).
#include "SurfaceFilmThermalContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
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
    // Flow past the shelves drives drainage through the reconstructed faces.
    constexpr float basinSpeedMetersPerSecond = 2.0f;
    basin.momentumEastMetersSquaredPerSecond = basin.fluidDepthMeters * basinSpeedMetersPerSecond;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells(engine::gpu::gpuSurfaceTotalCellCount, basin);
    constexpr std::array initialFilmDepthsMeters{2.0e-12f, 2.0e-10f};
    const std::array drainingFilmIndices{filmIndex, flatSurfaceIndex(0U, centerIndex, centerIndex + 64U)};
    for (std::size_t film = 0; film < drainingFilmIndices.size(); ++film) {
        auto& cell = surfaceCells[drainingFilmIndices[film]];
        cell = makeWaterCell(initialFilmDepthsMeters[film]);
        cell.bedrockElevationMeters = 5.0f;
    }
    if (!gpu::uploadActiveSurfaceStatesBlocking(resources, surfaceCells)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
    constexpr auto cellBytes = static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceCellState));
    const SDL_GPUTransferBufferCreateInfo readbackInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, cellBytes * static_cast<std::uint32_t>(drainingFilmIndices.size()), 0U,
    };
    const auto releaseReadback = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseReadback)> filmReadback(
        SDL_CreateGPUTransferBuffer(device, &readbackInformation), releaseReadback
    );
    if (!filmReadback) {
        return false;
    }

    auto previousDepthsMeters = initialFilmDepthsMeters;
    std::array previousTemperaturesKelvin{initialTemperatureKelvin, initialTemperatureKelvin};
    auto peakTemperaturesKelvin = previousTemperaturesKelvin;
    std::array<float, drainingFilmIndices.size()> greatestWarmingStepsKelvin{};
    std::array<float, drainingFilmIndices.size()> largestResiduesInUnitsInLastPlace{};
    std::array drainingPassed{true, true};
    constexpr int drainageTickCount = 160;
    for (int step = 0; step < drainageTickCount; ++step) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        gpu::dispatchSurfaceStep(commandBuffer, resources, world, world.surfaceAnchor,
            engine::world::readWorldSimulationClock(world), stepSeconds);
        auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        // Inspect both columns after each production tick without downloading the full AMR grid.
        for (std::uint32_t film = 0; film < drainingFilmIndices.size(); ++film) {
            const SDL_GPUBufferRegion source{
                resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
                cellBytes * static_cast<std::uint32_t>(drainingFilmIndices[film]),
                cellBytes,
            };
            const SDL_GPUTransferBufferLocation destination{filmReadback.get(), cellBytes * film};
            SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
        }
        SDL_EndGPUCopyPass(copyPass);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (!finished) {
            return false;
        }
        const auto* samples = static_cast<const std::byte*>(
            SDL_MapGPUTransferBuffer(device, filmReadback.get(), false)
        );
        if (samples == nullptr) {
            return false;
        }
        for (std::size_t film = 0; film < drainingFilmIndices.size(); ++film) {
            engine::gpu::GpuSurfaceCellState cell{};
            std::memcpy(&cell, samples + cellBytes * film, sizeof(cell));
            const double specificEnthalpy = readWaterEnthalpy(cell) / cell.fluidDepthMeters;
            const float highMagnitude = std::abs(cell.depthTemperatureProduct);
            const float unitInLastPlace =
                std::nextafter(highMagnitude, std::numeric_limits<float>::infinity()) - highMagnitude;
            const float residueInUnitsInLastPlace = std::abs(cell.depthTemperatureProductLow) / unitInLastPlace;
            const float warmingKelvin = cell.temperatureKelvin - previousTemperaturesKelvin[film];
            // Cooling over the measurement window is below the thermodynamic readback resolution in this 2 km column.
            // Allow float transport roundoff while rejecting secular heating, freezing, and cancellation between words.
            drainingPassed[film] = drainingPassed[film] && cell.fluidDepthMeters > 0.0f &&
                cell.fluidDepthMeters < previousDepthsMeters[film] && cell.solidFraction == 0.0f &&
                std::abs(specificEnthalpy - initialSpecificEnthalpy) < 0.005 &&
                std::abs(cell.temperatureKelvin - initialTemperatureKelvin) < 0.005f &&
                warmingKelvin < 0.001f && residueInUnitsInLastPlace <= 0.5f;
            previousDepthsMeters[film] = cell.fluidDepthMeters;
            previousTemperaturesKelvin[film] = cell.temperatureKelvin;
            peakTemperaturesKelvin[film] = std::max(peakTemperaturesKelvin[film], cell.temperatureKelvin);
            greatestWarmingStepsKelvin[film] = std::max(greatestWarmingStepsKelvin[film], warmingKelvin);
            largestResiduesInUnitsInLastPlace[film] = std::max(
                largestResiduesInUnitsInLastPlace[film], residueInUnitsInLastPlace
            );
        }
        SDL_UnmapGPUTransferBuffer(device, filmReadback.get());
        engine::world::advanceWorldSimulationClock(world, stepSeconds);
    }
    for (std::size_t film = 0; film < drainingFilmIndices.size(); ++film) {
        drainingPassed[film] = drainingPassed[film] && previousDepthsMeters[film] < 1.0e-18f;
        std::printf(
            "[test-gpu] #330 draining film (%d ticks): depth %.6e -> %.6e m, peak T=%.6f K, maximum tick warming=%+.6f K, "
            "maximum residue=%g ulp (%s)\n",
            drainageTickCount, initialFilmDepthsMeters[film], previousDepthsMeters[film], peakTemperaturesKelvin[film],
            greatestWarmingStepsKelvin[film], largestResiduesInUnitsInLastPlace[film],
            drainingPassed[film] ? "PASS" : "FAIL"
        );
    }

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
    return drainingPassed[0] && drainingPassed[1] && geothermalPassed;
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
