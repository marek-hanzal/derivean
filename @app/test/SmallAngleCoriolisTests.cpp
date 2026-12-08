#include "SmallAngleCoriolisTests.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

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
constexpr std::uint32_t surfaceCenter = engine::gpu::gpuSurfaceDomainHalfDimension;

bool stepWaterFixture(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& world,
    engine::gpu::GpuSurfaceCellState& centerCell
) {
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    engine::gpu::GpuSurfaceCellState waterCell{};
    waterCell.fluidDepthMeters = static_cast<float>(waterDepthMeters);
    waterCell.momentumEastMetersSquaredPerSecond = static_cast<float>(waterDepthMeters * eastwardSpeedMetersPerSecond);
    waterCell.temperatureKelvin = static_cast<float>(waterTemperatureKelvin);
    waterCell.depthTemperatureProduct = static_cast<float>(world.initialPlanetState.depthTemperatureProduct.front());
    waterCell.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    waterCell.thermodynamicMaterialIndex = waterCell.gpuMaterialIndex;
    std::vector surfaceStates(engine::gpu::gpuSurfaceTotalCellCount, waterCell);
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    stepEngineDesktopOrder(graphicsDevice, simulationEngine, world, stepSeconds);
    if (world.completedSimulationSteps != 1U ||
        !simulationEngine.syncCurrentPlanetStateBlocking(world) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceStates) ||
        surfaceStates.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        return false;
    }

    centerCell = surfaceStates[flatSurfaceIndex(0U, surfaceCenter, surfaceCenter)];
    return centerCell.fluidDepthMeters == waterDepthMeters &&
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
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, {1.0, 1.0, 0.0});

    return world;
}

} // namespace

bool verifySmallAngleCoriolis(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = makeWaterFixture(false);
    auto rotatingWorld = makeWaterFixture(true);
    engine::gpu::GpuSurfaceCellState controlCenter{}, rotatingCenter{};
    if (!stepWaterFixture(graphicsDevice, world, controlCenter) ||
        !stepWaterFixture(graphicsDevice, rotatingWorld, rotatingCenter)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#355): 60 Hz live step, conservation, or readback failed\n");
        return false;
    }

    // One f-plane frame rotates uniform eastward flow by -2 * spin * sin(latitude) * seconds.
    // Residual drag multiplies both components, so the angle and comparison to the no-spin norm isolate the rotation.
    const double polarAngleRadians =
        2.0 * world.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond * stepSeconds;
    const double expectedSurfaceAngleRadians = -polarAngleRadians * world.surfaceAnchor.anchorDirection.coordinateY;
    const double surfaceAngleRadians = std::atan2(
        rotatingCenter.momentumNorthMetersSquaredPerSecond, rotatingCenter.momentumEastMetersSquaredPerSecond
    ) - std::atan2(controlCenter.momentumNorthMetersSquaredPerSecond, controlCenter.momentumEastMetersSquaredPerSecond);
    const double surfaceRelativeError = std::abs(surfaceAngleRadians / expectedSurfaceAngleRadians - 1.0);
    const double surfaceMomentumRatio = std::hypot(
        rotatingCenter.momentumEastMetersSquaredPerSecond, rotatingCenter.momentumNorthMetersSquaredPerSecond
    ) / std::hypot(controlCenter.momentumEastMetersSquaredPerSecond, controlCenter.momentumNorthMetersSquaredPerSecond);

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
    // Rotation should conserve momentum norm, allowing several binary32 roundoffs in transport and the five D0 substeps.
    constexpr double relativeMomentumTolerance = 2.0e-6;
    const bool passed = northernSamples > 0U && southernSamples > 0U &&
        surfaceRelativeError < relativeDeflectionTolerance && maximumPlanetRelativeError < relativeDeflectionTolerance &&
        std::abs(surfaceMomentumRatio - 1.0) < relativeMomentumTolerance &&
        maximumPlanetMomentumError < relativeMomentumTolerance;
    std::printf(
        "[test-gpu] #355 Coriolis 60 Hz: D0 angle %.9g rad (expected %.9g, relative error %.3e, norm error %.3e), "
        "planet relative error %.3e, norm error %.3e (%zu north / %zu south cells): %s\n",
        surfaceAngleRadians, expectedSurfaceAngleRadians, surfaceRelativeError, std::abs(surfaceMomentumRatio - 1.0),
        maximumPlanetRelativeError, maximumPlanetMomentumError, northernSamples, southernSamples, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
