#include "SmallAngleCoriolisTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double stepSeconds = 1.0 / 60.0;
constexpr double waterDepthMeters = 4.0;
constexpr double waterTemperatureKelvin = 290.0;
constexpr double eastwardSpeedMetersPerSecond = 0.5;
constexpr auto waterMaterial = simulation::material::MaterialIdentifier::Water;

bool stepWaterFixture(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& world
) {
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    stepEngineDesktopOrder(graphicsDevice, simulationEngine, world, stepSeconds);
    return world.completedSimulationSteps == 1U &&
        simulationEngine.syncCurrentPlanetStateBlocking(world) &&
        std::abs(world.latestPlanetDiagnostics.relativeMassDrift) < 1.0e-6;
}

engine::world::SimulationWorldState makeWaterFixture(bool enableCoriolisForce) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = waterMaterial;
    configuration.referenceFluidDepthMeters = waterDepthMeters;
    configuration.initialMeanTemperatureKelvin = waterTemperatureKelvin;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.turbulentBasalDragCoefficient = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.astronomyConfiguration.enableTidalSpinEvolution = false;
    configuration.astronomyConfiguration.enableCoriolisForce = enableCoriolisForce;
    simulation::planet::applyPlanetPhysicsToggles(configuration, {false, false, false, false});
    configuration.interiorConfiguration.enableRadiogenicDecay = false;

    auto& initialState = world.initialPlanetState;
    initialState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    const double columnEnthalpy = waterDepthMeters *
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double columnMomentum = waterDepthMeters * eastwardSpeedMetersPerSecond;
    const auto& cellDirections = world.planetGrid.cellDirections;
    for (std::size_t cellIndex = 0U; cellIndex < cellDirections.size(); ++cellIndex) {
        initialState.fluidDepthMeters[cellIndex] = waterDepthMeters;
        initialState.depthTemperatureProduct[cellIndex] = columnEnthalpy;
        const auto& direction = cellDirections[cellIndex];
        // Smooth eastward zonal flow. Its spin-axis momentum starts at zero.
        initialState.momentumComponentX[cellIndex] = columnMomentum * direction.coordinateZ;
        initialState.momentumComponentY[cellIndex] = 0.0;
        initialState.momentumComponentZ[cellIndex] = -columnMomentum * direction.coordinateX;
    }
    world.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        world.planetGrid, configuration, initialState
    );
    initialState.initialTotalFluidMassKilograms = world.latestPlanetDiagnostics.totalFluidMassKilograms;
    world.currentPlanetState = initialState;

    return world;
}

} // namespace

bool verifySmallAngleCoriolis(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = makeWaterFixture(false);
    auto rotatingWorld = makeWaterFixture(true);
    if (!stepWaterFixture(graphicsDevice, world) ||
        !stepWaterFixture(graphicsDevice, rotatingWorld)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#355): 60 Hz live step, conservation, or readback failed\n");
        return false;
    }

    // One f-plane frame rotates uniform eastward flow by -2 * spin * sin(latitude) * seconds.
    // Residual drag multiplies both components, so the angle and comparison to the no-spin norm isolate the rotation.
    const double polarAngleRadians =
        2.0 * world.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond * stepSeconds;
    const auto& cellDirections = world.planetGrid.cellDirections;
    const auto& controlPlanet = world.currentPlanetState;
    const auto& rotatingPlanet = rotatingWorld.currentPlanetState;
    double maximumPlanetRelativeError = 0.0;
    double maximumPlanetMomentumError = 0.0;
    std::size_t northernSamples = 0U;
    std::size_t southernSamples = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < cellDirections.size(); ++cellIndex) {
        const double latitudeSine = cellDirections[cellIndex].coordinateY;
        // Roughly 1.1–4.6 degrees from the equator. At 60 Hz, angles here are about 5e-8–2e-7 rad.
        if (std::abs(latitudeSine) < 0.02 || std::abs(latitudeSine) > 0.08) {
            continue;
        }
        northernSamples += latitudeSine > 0.0;
        southernSamples += latitudeSine < 0.0;
        const double controlMomentum = std::hypot(
            controlPlanet.momentumComponentX[cellIndex],
            controlPlanet.momentumComponentY[cellIndex],
            controlPlanet.momentumComponentZ[cellIndex]
        );
        // North projects onto the spin axis by cos(latitude). Subtract the control to remove the transport contribution.
        const double expectedSpinAxisDeflection = -controlMomentum * std::sqrt(1.0 - latitudeSine * latitudeSine) *
            std::sin(polarAngleRadians * latitudeSine);
        const double spinAxisDeflection =
            rotatingPlanet.momentumComponentY[cellIndex] - controlPlanet.momentumComponentY[cellIndex];
        const double planetRelativeError = std::abs(spinAxisDeflection / expectedSpinAxisDeflection - 1.0);
        const double rotatingMomentum = std::hypot(
            rotatingPlanet.momentumComponentX[cellIndex],
            rotatingPlanet.momentumComponentY[cellIndex],
            rotatingPlanet.momentumComponentZ[cellIndex]
        );
        const double planetMomentumError = std::abs(rotatingMomentum / controlMomentum - 1.0);
        if (!std::isfinite(planetRelativeError) || !std::isfinite(planetMomentumError)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#355): invalid planet momentum at cell %zu\n", cellIndex);
            return false;
        }
        maximumPlanetRelativeError = std::max(maximumPlanetRelativeError, planetRelativeError);
        maximumPlanetMomentumError = std::max(maximumPlanetMomentumError, planetMomentumError);
    }

    // Bound weak-turn error well below the reported ~12% hardware quantization, allowing unrelated FP32 flux/drag rounding.
    constexpr double relativeDeflectionTolerance = 3.0e-3;
    // Rotation should conserve momentum norm, allowing several binary32 roundoffs in transport.
    constexpr double relativeMomentumTolerance = 2.0e-6;
    const bool passed = northernSamples > 0U && southernSamples > 0U &&
        maximumPlanetRelativeError < relativeDeflectionTolerance && maximumPlanetMomentumError < relativeMomentumTolerance;
    std::printf(
        "[test-gpu] #355 Coriolis 60 Hz: "
        "planet relative error %.3e, norm error %.3e (%zu north / %zu south cells): %s\n",
        maximumPlanetRelativeError, maximumPlanetMomentumError, northernSamples, southernSamples, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
