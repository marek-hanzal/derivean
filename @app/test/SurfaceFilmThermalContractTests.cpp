#include "SurfaceFilmThermalContractTests.hpp"

#include "GpuContractTestHelpers.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"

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
    bool enableGeothermalExchange
) {
    namespace material = derivean::simulation::material;
    constexpr float initialTemperatureKelvin = 290.0f;
    constexpr float thermalColumnDepthMeters = 100.0f;
    constexpr double stepSeconds = 1.0 / 60.0;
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
    // A one-tick jump isolates the production thermal dispatch used by both live steps and jumps.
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

    bool passed = enableGeothermalExchange ? referenceChangePerMeter > 0.0 : referenceChangePerMeter < 0.0;
    for (std::size_t caseIndex = 0; caseIndex < filmDepthsMeters.size(); ++caseIndex) {
        const auto& original = originalCells[caseIndex];
        const auto& updated = surfaceCells[flatSurfaceIndex(0U, centerIndex + static_cast<std::uint32_t>(caseIndex), centerIndex)];
        const double enthalpyChange = readWaterEnthalpy(updated) - readWaterEnthalpy(original);
        const double expectedChange = referenceChangePerMeter * original.fluidDepthMeters;
        const double radiated = static_cast<double>(updated.cumulativeRadiatedDepthTemperature) +
            updated.cumulativeRadiatedDepthTemperatureLow;
        const bool isDry = original.fluidDepthMeters == 0.0f;
        const double energyTolerance = std::abs(expectedChange) * 0.02;
        const bool energyMatches = isDry
            ? updated.depthTemperatureProduct == 0.0f && updated.depthTemperatureProductLow == 0.0f && radiated == 0.0
            : std::abs(enthalpyChange - expectedChange) <= energyTolerance &&
                (enableGeothermalExchange || std::abs(radiated + enthalpyChange) <= energyTolerance);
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
            "[test-gpu] #164 %s cell %zu: depth=%.4f mm T=%.6f K solid=%.3f momentum=(%g,%g) "
            "enthalpy delta=%+.9e / %+.9e K*m radiated=%+.9e K*m (%s)\n",
            enableGeothermalExchange ? "geothermal" : "longwave", caseIndex,
            1000.0 * updated.fluidDepthMeters, updated.temperatureKelvin, updated.solidFraction,
            updated.momentumEastMetersSquaredPerSecond, updated.momentumNorthMetersSquaredPerSecond,
            enthalpyChange, expectedChange, radiated, columnPassed ? "PASS" : "FAIL"
        );
        passed = passed && columnPassed;
    }
    return passed;
}

} // namespace

bool verifySurfaceFilmThermalDepth(const render::device::GraphicsDevice& graphicsDevice) {
    const bool longwavePassed = verifyThermalFilmPass(graphicsDevice, false);
    const bool geothermalPassed = verifyThermalFilmPass(graphicsDevice, true);
    return longwavePassed && geothermalPassed;
}

} // namespace derivean::application::test
