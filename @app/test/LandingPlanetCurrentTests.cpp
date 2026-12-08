// The paused landing fixture varies source current and radial momentum to verify the same conservative momentum transfer (254 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "math/type/Vector3Double.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

std::array<double, 2> sampleVelocityInAnchorFrame(
    const engine::world::SimulationWorldState& worldState,
    const simulation::math::Vector3Double& queryDirection
) {
    namespace math = simulation::math;
    const auto sample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState, queryDirection
    );
    math::Vector3Double queryEast{};
    math::Vector3Double queryNorth{};
    simulation::sphere::computeGeographicEastNorthTangents(queryDirection, queryEast, queryNorth);
    const auto velocity = math::addVectors(
        math::scaleVector(queryEast, sample.flowEastMetersPerSecond),
        math::scaleVector(queryNorth, sample.flowNorthMetersPerSecond)
    );
    return {
        math::computeDotProduct(velocity, worldState.surfaceAnchor.eastAxis),
        math::computeDotProduct(velocity, worldState.surfaceAnchor.northAxis),
    };
}

engine::world::SimulationWorldState makePausedWaterWorld() {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = 290.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.referenceFluidDepthMeters = 100.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, {-1.0, 0.0, 0.0});
    worldState.isSimulationPaused = true;
    return worldState;
}

simulation::math::Vector3Double sampleDirectionAtSurfaceOffset(
    const engine::voxel::SurfaceAnchor& anchor,
    double eastMeters,
    double northMeters,
    double planetRadiusMeters
) {
    namespace math = simulation::math;
    const auto displacement = math::addVectors(
        math::scaleVector(anchor.eastAxis, eastMeters),
        math::scaleVector(anchor.northAxis, northMeters)
    );
    const double angularDistance = std::hypot(eastMeters, northMeters) / planetRadiusMeters;
    return math::addVectors(
        math::scaleVector(anchor.upAxis, std::cos(angularDistance)),
        math::scaleVector(math::normalizeVector(displacement), std::sin(angularDistance))
    );
}

bool verifyPausedLandingCurrent(const render::device::GraphicsDevice& graphicsDevice, bool hasCurrent) {
    namespace math = simulation::math;
    auto worldState = makePausedWaterWorld();
    const auto& configuration = worldState.planetConfiguration;

    // Nonuniform depths and speeds distinguish interpolation of conserved momentum from averaging vertex velocities.
    auto& initialState = worldState.initialPlanetState;
    const double specificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        configuration.initialMeanTemperatureKelvin, configuration.primaryFluidMaterial
    );
    const math::Vector3Double planetVelocity = hasCurrent ? math::Vector3Double{1.0, -0.75, -2.0} : math::Vector3Double{};
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        const double depthMeters = 40.0 * (1.0 + static_cast<double>(cellIndex % 3U));
        const double velocityScale = 0.6 + 0.2 * static_cast<double>(cellIndex % 4U);
        const auto columnMomentum = math::scaleVector(
            math::projectOntoTangentPlane(planetVelocity, worldState.planetGrid.cellDirections[cellIndex]),
            depthMeters * velocityScale
        );
        initialState.fluidDepthMeters[cellIndex] = depthMeters;
        initialState.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy;
        initialState.momentumComponentX[cellIndex] = columnMomentum.coordinateX;
        initialState.momentumComponentY[cellIndex] = columnMomentum.coordinateY;
        initialState.momentumComponentZ[cellIndex] = columnMomentum.coordinateZ;
    }
    worldState.currentPlanetState = initialState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }

    const std::array<math::Vector3Double, 2> landingDirections{{
        {1.0, 0.0, 0.0},
        math::normalizeVector({-0.4, 0.6, 0.7}),
    }};
    const std::size_t landingCount = hasCurrent ? landingDirections.size() : 1U;
    // The projected velocities are of order 1 m/s. This allows FP32 interpolation and geodesic rounding.
    constexpr double velocityToleranceMetersPerSecond = 2.0e-4;
    for (std::size_t landingIndex = 0U; landingIndex < landingCount; ++landingIndex) {
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(worldState, landingDirections[landingIndex]);
        simulationEngine.preparePendingSurfaceTransition(worldState);
        const auto& anchor = worldState.surfaceAnchor;
        const auto& probe = simulationEngine.latestProbeResult();
        std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
        if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
            math::computeDotProduct(anchor.anchorDirection, landingDirections[landingIndex]) < 1.0 - 1.0e-10 ||
            worldState.completedSimulationSteps != 0ULL || probe.patchValidFlag <= 0.5f ||
            probe.footMobileFluidDepthMeters <= 0.0f || !simulationEngine.downloadActiveSurfaceStates(surfaceStates)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#233) paused landing or probe did not commit\n");
            return false;
        }

        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double centerOffsetMeters = 0.5 * engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
            const auto cornerDirection = sampleDirectionAtSurfaceOffset(
                anchor, centerOffsetMeters, centerOffsetMeters, configuration.planetRadiusMeters
            );
            const auto expected = sampleVelocityInAnchorFrame(worldState, cornerDirection);
            constexpr std::uint32_t middleCell = engine::gpu::gpuSurfaceDomainDimension / 2U;
            const auto& cell = surfaceStates[flatSurfaceIndex(domainIndex, middleCell, middleCell)];
            const double velocityEast = cell.momentumEastMetersSquaredPerSecond / cell.fluidDepthMeters;
            const double velocityNorth = cell.momentumNorthMetersSquaredPerSecond / cell.fluidDepthMeters;
            if (!(cell.fluidDepthMeters > 0.0f &&
                  std::abs(velocityEast - expected[0]) <= velocityToleranceMetersPerSecond &&
                  std::abs(velocityNorth - expected[1]) <= velocityToleranceMetersPerSecond)) {
                std::fprintf(
                    stderr, "[test-gpu] FAILED (#233) landing=%zu domain=%u flow=(%.6f, %.6f) expected=(%.6f, %.6f) m/s\n",
                    landingIndex, domainIndex, velocityEast, velocityNorth, expected[0], expected[1]
                );
                return false;
            }
        }

        const auto expectedProbe = sampleVelocityInAnchorFrame(worldState, anchor.anchorDirection);
        if (!((!hasCurrent || std::hypot(expectedProbe[0], expectedProbe[1]) >= 0.5) &&
              std::abs(probe.footFlowVelocityEastMetersPerSecond - expectedProbe[0]) <= velocityToleranceMetersPerSecond &&
              std::abs(probe.footFlowVelocityNorthMetersPerSecond - expectedProbe[1]) <= velocityToleranceMetersPerSecond)) {
            std::fprintf(
                stderr, "[test-gpu] FAILED (#233) landing=%zu probe=(%.6f, %.6f) expected=(%.6f, %.6f) m/s\n",
                landingIndex, probe.footFlowVelocityEastMetersPerSecond, probe.footFlowVelocityNorthMetersPerSecond,
                expectedProbe[0], expectedProbe[1]
            );
            return false;
        }
        std::printf(
            "[test-gpu] #233 paused landing moving=%d target=%zu probe=(%.6f, %.6f) m/s: PASS in all four domains\n",
            hasCurrent ? 1 : 0, landingIndex, probe.footFlowVelocityEastMetersPerSecond, probe.footFlowVelocityNorthMetersPerSecond
        );
    }
    return true;
}

bool verifyRadialMomentumCancellation(const render::device::GraphicsDevice& graphicsDevice) {
    namespace math = simulation::math;
    auto worldState = makePausedWaterWorld();
    auto& initialState = worldState.initialPlanetState;
    const auto& grid = worldState.planetGrid;
    const auto triangle = simulation::sphere::locateDelaunayBarycentric(grid, {1.0, 0.0, 0.0});
    const std::uint32_t firstCell = triangle.vertexCellIndices[0];
    const std::uint32_t secondCell = triangle.vertexCellIndices[1];
    const auto midpointDirection = math::normalizeVector(
        math::addVectors(grid.cellDirections[firstCell], grid.cellDirections[secondCell])
    );

    // Equal-depth currents directed toward one another leave only radial momentum at the edge midpoint.
    constexpr double seededSpeedMetersPerSecond = 40.0;
    for (const std::uint32_t cellIndex : {firstCell, secondCell}) {
        const auto tangentDirection =
            math::normalizeVector(math::projectOntoTangentPlane(midpointDirection, grid.cellDirections[cellIndex]));
        const auto momentum = math::scaleVector(
            tangentDirection, seededSpeedMetersPerSecond * initialState.fluidDepthMeters[cellIndex]
        );
        initialState.momentumComponentX[cellIndex] = momentum.coordinateX;
        initialState.momentumComponentY[cellIndex] = momentum.coordinateY;
        initialState.momentumComponentZ[cellIndex] = momentum.coordinateZ;
    }
    worldState.currentPlanetState = initialState;

    constexpr std::uint32_t coarseDomain = engine::gpu::gpuSurfaceDomainCount - 1U;
    constexpr std::uint32_t farEastCell = engine::gpu::gpuSurfaceDomainDimension - 1U;
    constexpr std::uint32_t middleNorthCell = engine::gpu::gpuSurfaceDomainDimension / 2U;
    constexpr double spacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[coarseDomain];
    constexpr double eastMeters = (static_cast<double>(middleNorthCell) - 0.5) * spacingMeters;
    constexpr double northMeters = 0.5 * spacingMeters;
    const double radiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    const auto midpointAnchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, midpointDirection);
    const auto landingDirection = sampleDirectionAtSurfaceOffset(midpointAnchor, -eastMeters, -northMeters, radiusMeters);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(worldState, landingDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);

    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
    if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        worldState.completedSimulationSteps != 0ULL || !simulationEngine.downloadActiveSurfaceStates(surfaceStates)) {
        return false;
    }
    const auto queryDirection = sampleDirectionAtSurfaceOffset(worldState.surfaceAnchor, eastMeters, northMeters, radiusMeters);
    const auto expected = sampleVelocityInAnchorFrame(worldState, queryDirection);
    const auto& cell = surfaceStates[flatSurfaceIndex(coarseDomain, farEastCell, middleNorthCell)];
    const double velocityEast = cell.momentumEastMetersSquaredPerSecond / cell.fluidDepthMeters;
    const double velocityNorth = cell.momentumNorthMetersSquaredPerSecond / cell.fluidDepthMeters;
    constexpr double velocityToleranceMetersPerSecond = 2.0e-4;
    const bool matches = cell.fluidDepthMeters > 0.0f && std::hypot(expected[0], expected[1]) <= 1.0e-3 &&
        std::abs(velocityEast - expected[0]) <= velocityToleranceMetersPerSecond &&
        std::abs(velocityNorth - expected[1]) <= velocityToleranceMetersPerSecond;
    std::fprintf(
        matches ? stdout : stderr,
        "[test-gpu] #233 D3 edge flow=(%.7f, %.7f) expected=(%.7f, %.7f) m/s: %s\n",
        velocityEast, velocityNorth, expected[0], expected[1], matches ? "PASS" : "FAIL"
    );
    return matches;
}

} // namespace

bool verifyLandingPlanetCurrent(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyPausedLandingCurrent(graphicsDevice, false) &&
        verifyPausedLandingCurrent(graphicsDevice, true) &&
        verifyRadialMomentumCancellation(graphicsDevice);
}

} // namespace derivean::application::test
