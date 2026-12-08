#include "RadiativePhaseBoundaryTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test {
namespace {

using simulation::material::MaterialIdentifier;

struct PhaseBoundaryCase {
    const char* name;
    MaterialIdentifier startingMaterial;
    MaterialIdentifier finalMaterial;
    double backgroundTemperatureKelvin;
    double durationSeconds;
    double controlOffsetFromSolidusKelvin;
};

bool verifyBoundaryCase(
    const render::device::GraphicsDevice& graphicsDevice,
    const PhaseBoundaryCase& fixture
) {
    using namespace simulation::material;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    const auto thermodynamicMaterial = resolveThermodynamicMaterialIdentifier(fixture.startingMaterial);
    const auto properties = getMaterialProperties(thermodynamicMaterial);
    const double controlTemperatureKelvin = properties.solidusTemperatureKelvin + fixture.controlOffsetFromSolidusKelvin;
    const bool warming = fixture.controlOffsetFromSolidusKelvin < 0.0;
    configuration.primaryFluidMaterial = fixture.startingMaterial;
    configuration.referenceFluidDepthMeters = 1.0;
    configuration.initialMeanTemperatureKelvin = controlTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.spaceBackgroundTemperatureKelvin = fixture.backgroundTemperatureKelvin;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;

    auto& initial = world.initialPlanetState;
    initial = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    // Construct neighboring enthalpies around the solidus as represented by the packed float material parameters.
    const float solidHeatCapacityRatio = static_cast<float>(computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial));
    const float solidusTemperatureKelvin = static_cast<float>(properties.solidusTemperatureKelvin);
    const float solidusEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float towardInitialPhase = warming ? 0.0f : std::numeric_limits<float>::infinity();
    constexpr std::size_t controlIndex = 0;
    constexpr std::size_t adjacentSampleCount = 4;
    float adjacentEnthalpy = solidusEnthalpy;
    for (std::size_t cellIndex = 1; cellIndex <= adjacentSampleCount; ++cellIndex) {
        adjacentEnthalpy = std::nextafter(adjacentEnthalpy, towardInitialPhase);
        const auto phase = equilibratePhaseFromEnthalpy(adjacentEnthalpy, fixture.startingMaterial);
        initial.depthTemperatureProduct[cellIndex] = adjacentEnthalpy * initial.fluidDepthMeters[cellIndex];
        initial.temperatureKelvin[cellIndex] = phase.temperatureKelvin;
        initial.solidFraction[cellIndex] = phase.solidFraction;
        initial.cellMaterialIdentifiers[cellIndex] = phase.effectiveMaterialIdentifier;
    }
    world.currentPlanetState = initial;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine simulation;
    if (!simulation.initialize(graphicsDevice, world)) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    const auto previousSteps = world.completedSimulationSteps;
    simulation.dispatchRadiativeTimeJump(commandBuffer, world, fixture.durationSeconds);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulation.trackSubmittedFence(fence, false, &world);
    if (fence == nullptr || world.completedSimulationSteps != previousSteps + 1U ||
        !simulation.syncCurrentPlanetStateBlocking(world)) {
        std::fprintf(stderr, "[test-gpu] #352 %s: expected one canonical radiative dispatch with readback\n", fixture.name);
        return false;
    }

    const auto& finalState = world.currentPlanetState;
    const double controlFinalTemperature = finalState.temperatureKelvin[controlIndex];
    // The control starts 0.1 K farther from solidus. Both columns should finish in the same single phase.
    constexpr double temperatureAgreementKelvin = 0.25;
    constexpr double relativeBudgetTolerance = 1.0e-7;
    bool passed = true;
    for (std::size_t cellIndex = controlIndex; cellIndex <= adjacentSampleCount; ++cellIndex) {
        const double temperature = finalState.temperatureKelvin[cellIndex];
        const double expectedSolidFraction = warming ? 0.0 : 1.0;
        const double radiated = finalState.cumulativeRadiatedDepthTemperature[cellIndex];
        const double initialEnthalpy = initial.depthTemperatureProduct[cellIndex];
        const double finalEnthalpy = finalState.depthTemperatureProduct[cellIndex];
        const double relativeBudgetResidual = std::abs(finalEnthalpy + radiated - initialEnthalpy) / initialEnthalpy;
        const bool passedSolidus = warming
            ? temperature > properties.liquidusTemperatureKelvin && temperature <= fixture.backgroundTemperatureKelvin
            : temperature < properties.solidusTemperatureKelvin && temperature >= fixture.backgroundTemperatureKelvin;
        const bool casePassed = passedSolidus && std::abs(temperature - controlFinalTemperature) < temperatureAgreementKelvin &&
            finalState.cellMaterialIdentifiers[cellIndex] == fixture.finalMaterial &&
            finalState.solidFraction[cellIndex] == expectedSolidFraction &&
            finalState.fluidDepthMeters[cellIndex] == initial.fluidDepthMeters[cellIndex] &&
            (warming ? radiated < 0.0 : radiated > 0.0) &&
            relativeBudgetResidual <= relativeBudgetTolerance;
        std::printf(
            "[test-gpu] #352 %s, %zu ULP from solidus (0=control): H=%.9f -> %.6f K m, "
            "T=%.6f K, solid=%.6f, residual=%.3g (%s)\n",
            fixture.name, cellIndex, initialEnthalpy, finalEnthalpy, temperature,
            finalState.solidFraction[cellIndex], relativeBudgetResidual, casePassed ? "PASS" : "FAIL"
        );
        passed &= casePassed;
    }
    return passed;
}

} // namespace

bool verifyRadiativePhaseBoundaryTransit(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double secondsPerHour = 3600.0;
    constexpr double julianMonthSeconds = 365.25 / 12.0 * 24.0 * secondsPerHour;
    const std::array cases{
        PhaseBoundaryCase{"ice warming", MaterialIdentifier::Water, MaterialIdentifier::Water, 400.0, julianMonthSeconds, -0.1},
        PhaseBoundaryCase{"magma cooling", MaterialIdentifier::SilicateMagma, MaterialIdentifier::Basalt, 300.0, 6.0 * secondsPerHour, 0.1},
    };
    bool passed = true;
    for (const auto& fixture : cases) {
        passed &= verifyBoundaryCase(graphicsDevice, fixture);
    }
    return passed;
}

} // namespace derivean::application::test
