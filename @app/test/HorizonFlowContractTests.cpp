#include "GpuContractTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

bool verifyHorizonFlow159(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    const auto& grid = world.planetGrid;
    auto& configuration = world.planetConfiguration;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    world.initialPlanetState = planet::initializePlanetState(grid, configuration);
    auto& initialState = world.initialPlanetState;

    // At Greenwich on the equator, east is -Z and north is +Y.
    const math::Vector3Double equatorDirection{1.0, 0.0, 0.0};
    const math::Vector3Double uniformVelocity{0.0, 4.0, -3.0};
    const auto setMomentum = [&](std::uint32_t cellIndex, const math::Vector3Double& momentum) {
        initialState.momentumComponentX[cellIndex] = momentum.coordinateX;
        initialState.momentumComponentY[cellIndex] = momentum.coordinateY;
        initialState.momentumComponentZ[cellIndex] = momentum.coordinateZ;
    };
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        setMomentum(cellIndex, math::scaleVector(
            math::projectOntoTangentPlane(uniformVelocity, grid.cellDirections[cellIndex]),
            initialState.fluidDepthMeters[cellIndex]
        ));
    }

    // Different depths produce different speeds, but opposite column momenta cancel at the edge midpoint.
    const auto oppositeSide = sphere::locateDelaunayBarycentric(grid, {-1.0, 0.0, 0.0});
    const auto firstCell = oppositeSide.vertexCellIndices[0];
    const auto secondCell = oppositeSide.vertexCellIndices[1];
    const auto& firstDirection = grid.cellDirections[firstCell];
    const auto& secondDirection = grid.cellDirections[secondCell];
    const auto midpointDirection = math::normalizeVector(math::addVectors(firstDirection, secondDirection));
    const auto edgeTangent = math::normalizeVector(math::computeCrossProduct(firstDirection, secondDirection));
    initialState.fluidDepthMeters[secondCell] *= 2.0;
    initialState.depthTemperatureProduct[secondCell] *= 2.0;
    const auto columnMomentum = math::scaleVector(edgeTangent, 3.0 * initialState.fluidDepthMeters[firstCell]);
    setMomentum(firstCell, columnMomentum);
    setMomentum(secondCell, math::scaleVector(columnMomentum, -1.0));

    world.currentPlanetState = initialState;
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, equatorDirection);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.isWalkModeEnabled = false;
    world.cameraState.surfacePositionMeters = {0.0f, 60000.0f, 0.0f};
    world.cameraState.surfacePitchRadians = -0.75f;
    world.cameraState.surfaceYawRadians = std::numbers::pi_v<float> / 2.0f;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world) || !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#159 horizon flow fixture GPU readback)\n");
        return false;
    }

    const auto horizonReport = engine::world::buildFrameDiagnosticReport(world, {}, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
    const auto& horizonColumn = horizonReport.inspectedVoxelColumn;
    const auto midpoint = planet::samplePlanetContinuousAtDirection(
        grid, configuration, world.currentPlanetState, midpointDirection
    );

    // At 0° longitude the fixture still points east close to the pole. The two angular offsets
    // straddle the old 1e-6 rad cutoff for switching to the polar basis.
    constexpr std::array<double, 2> horizontalOffsets{0.5e-6, 2.0e-6};
    // Projection across the roughly one-degree cells changes the uniform fixture by order angle squared.
    constexpr double uniformToleranceMetersPerSecond = 0.005;
    for (const double horizontalOffset : horizontalOffsets) {
        const math::Vector3Double nearPoleDirection{
            horizontalOffset, std::sqrt(1.0 - horizontalOffset * horizontalOffset), 0.0
        };
        const auto nearPole = planet::samplePlanetContinuousAtDirection(
            grid, configuration, world.currentPlanetState, nearPoleDirection
        );
        if (!(std::abs(nearPole.flowEastMetersPerSecond - 3.0) < uniformToleranceMetersPerSecond &&
              std::abs(nearPole.flowNorthMetersPerSecond) < uniformToleranceMetersPerSecond)) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#159 polar flow): horizontal offset=%.2g, east=%.6f m/s, north=%.6f m/s\n",
                horizontalOffset, nearPole.flowEastMetersPerSecond, nearPole.flowNorthMetersPerSecond
            );
            return false;
        }
    }

    // Allow FP32 input quantization and floating-point weights at the shared edge.
    constexpr double midpointToleranceMetersPerSecond = 1.0e-6;
    const bool passed =
        horizonColumn.hasValidHit && horizonColumn.localEastMeters > 60000.0 && horizonColumn.localEastMeters < 70000.0 &&
        std::abs(horizonColumn.flowEastMetersPerSecond - 3.0) < uniformToleranceMetersPerSecond &&
        std::abs(horizonColumn.flowNorthMetersPerSecond - 4.0) < uniformToleranceMetersPerSecond &&
        std::abs(horizonColumn.flowSpeedMetersPerSecond - 5.0) < uniformToleranceMetersPerSecond &&
        std::abs(midpoint.flowSpeedMetersPerSecond) < midpointToleranceMetersPerSecond;

    std::printf(
        "[test-gpu] #159 horizon flow %s: hit=%d eastward=%.1f km, flow=(%.6f E, %.6f N, %.6f speed) m/s, midpoint=%.9g m/s\n",
        passed ? "PASS" : "FAIL",
        horizonColumn.hasValidHit, horizonColumn.localEastMeters / 1000.0,
        horizonColumn.flowEastMetersPerSecond, horizonColumn.flowNorthMetersPerSecond, horizonColumn.flowSpeedMetersPerSecond,
        midpoint.flowSpeedMetersPerSecond
    );
    return passed;
}

} // namespace derivean::application::test
